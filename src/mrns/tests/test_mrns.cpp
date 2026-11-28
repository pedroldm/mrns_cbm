// Unit tests for MRNS. No framework: a test is a function that throws on failure.
//
// Several tests use independent oracles (a dense evaluator that does not use
// ColumnStore, brute force over every arrangement). The tests that run LKH are
// skipped when it is not found (set LKH_PATH, or build ../LKH/LKH).

#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../mrns.hpp"

using namespace mrns;
namespace fs = std::filesystem;

// ---- Mini framework ----------------------------------------------------------------

struct TestFailure : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct Skip {
    std::string why;
};
struct Test {
    std::string name;
    std::function<void()> fn;
};
static std::vector<Test>& registry() {
    static std::vector<Test> tests;
    return tests;
}
struct Registrar {
    Registrar(const char* name, std::function<void()> fn) { registry().push_back({name, std::move(fn)}); }
};
#define TEST(name)                                   \
    static void name();                              \
    static Registrar registrar_##name(#name, name); \
    static void name()
#define FAIL_AT(message) throw TestFailure(std::string(__FILE__) + ":" + std::to_string(__LINE__) + ": " + (message))
#define CHECK(cond)                                         \
    do {                                                    \
        if (!(cond)) FAIL_AT(std::string("CHECK failed: ") + #cond); \
    } while (0)
#define CHECK_EQ(a, b)                                                                                                    \
    do {                                                                                                                  \
        const long long va = static_cast<long long>(a), vb = static_cast<long long>(b);                                   \
        if (va != vb) FAIL_AT(std::string(#a " == " #b " failed: ") + std::to_string(va) + " vs " + std::to_string(vb)); \
    } while (0)
#define CHECK_THROWS(expr)                                                       \
    do {                                                                         \
        bool threw = false;                                                      \
        try {                                                                    \
            expr;                                                                \
        } catch (const std::exception&) {                                        \
            threw = true;                                                        \
        }                                                                        \
        if (!threw) FAIL_AT(std::string("expected an exception: ") + #expr);     \
    } while (0)

// ---- Helpers ---------------------------------------------------------------------------------

struct Matrix {
    int rows = 0, cols = 0;
    std::vector<std::vector<int>> a;  // a[row][col]
};

static std::mt19937& rng() {
    static std::mt19937 engine(12345);
    return engine;
}

static int randomInt(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng()); }

static Matrix randomMatrix(int rows, int cols, double density) {
    Matrix m;
    m.rows = rows;
    m.cols = cols;
    m.a.assign(rows, std::vector<int>(cols, 0));
    std::bernoulli_distribution one(density);
    for (auto& row : m.a)
        for (int& v : row) v = one(rng()) ? 1 : 0;
    return m;
}

// Removed (with everything in it) when the program exits.
struct TempDir {
    std::string path;
    TempDir() {
        std::string pattern = (fs::temp_directory_path() / "mrns-test-XXXXXX").string();
        if (!mkdtemp(pattern.data())) throw std::runtime_error("cannot create a temporary directory");
        path = pattern;
    }
    ~TempDir() {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
};
static const std::string& tmpDir() {
    static TempDir dir;
    return dir.path;
}

static int fileCounter = 0;
static std::string freshPath(const std::string& stem) { return tmpDir() + "/" + stem + std::to_string(fileCounter++); }

// Writes the matrix in the instance format: "rows cols", then per row its number
// of ones followed by their 1-based column indices.
static std::string writeInstance(const Matrix& m) {
    const std::string path = freshPath("instance");
    std::ofstream out(path);
    out << m.rows << ' ' << m.cols << '\n';
    for (const auto& row : m.a) {
        out << std::count(row.begin(), row.end(), 1);
        for (int c = 0; c < m.cols; c++)
            if (row[c]) out << ' ' << c + 1;
        out << '\n';
    }
    return path;
}

// Independent oracle: counts 1-blocks straight from the dense matrix.
static long blocksDense(const Matrix& m, const std::vector<int>& perm) {
    long blocks = 0;
    for (const auto& row : m.a)
        for (size_t k = 0; k < perm.size(); k++)
            if (row[perm[k]] == 1 && (k == 0 || row[perm[k - 1]] == 0)) blocks++;
    return blocks;
}

static std::vector<int> randomPerm(int n) {
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng());
    return perm;
}

static cbm_rng makeRng(uint64_t seed) {
    cbm_rng r;
    r.state = cbm_splitmix64(seed);
    return r;
}

static std::string lkhPath() {
    const char* env = std::getenv("LKH_PATH");
    return env ? env : "../LKH/LKH";
}
static void requireLkh() {
    if (access(lkhPath().c_str(), X_OK) != 0) throw Skip{"LKH not found at " + lkhPath()};
}

// Order and flips -> the tour that realises them, and the order it decodes to.
struct Arrangement {
    std::vector<int> tour, expected;
};
static Arrangement arrange(const ReducedTsp& tsp, const std::vector<int>& perm, const std::vector<int>& unitOrder, const std::vector<bool>& flip) {
    Arrangement r;
    r.tour.push_back(0);
    for (int u : unitOrder) {
        const Unit& unit = tsp.units[u];
        if (unit.size() == 1) {
            r.tour.push_back(tsp.firstNode[u]);
            r.expected.push_back(perm[unit.begin]);
        } else if (flip[u]) {
            r.tour.push_back(tsp.lastNode[u]);
            r.tour.push_back(tsp.firstNode[u]);
            for (int pos = unit.end; pos >= unit.begin; pos--) r.expected.push_back(perm[pos]);
        } else {
            r.tour.push_back(tsp.firstNode[u]);
            r.tour.push_back(tsp.lastNode[u]);
            for (int pos = unit.begin; pos <= unit.end; pos++) r.expected.push_back(perm[pos]);
        }
    }
    return r;
}

// Splits [0, n) into `parts` contiguous units at random positions.
static std::vector<Unit> randomUnits(int n, int parts) {
    std::vector<int> positions(n - 1);
    std::iota(positions.begin(), positions.end(), 1);
    std::shuffle(positions.begin(), positions.end(), rng());
    std::vector<int> cuts(positions.begin(), positions.begin() + (parts - 1));
    std::sort(cuts.begin(), cuts.end());
    std::vector<Unit> units;
    int start = 0;
    for (int c : cuts) {
        units.push_back({start, c - 1});
        start = c;
    }
    units.push_back({start, n - 1});
    return units;
}

// ---- Evaluation ------------------------------------------------------------------------------

TEST(count_blocks_matches_the_dense_oracle) {
    for (int t = 0; t < 60; t++) {
        const Matrix m = randomMatrix(randomInt(1, 70), randomInt(1, 40), 0.3);  // rows > 64 cover several words
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(m.cols);
        CHECK_EQ(countBlocks(cs, perm), blocksDense(m, perm));
    }
}

TEST(a_known_matrix_has_the_documented_block_counts) {
    // The 4 x 5 example of the ILS paper (Haddadi 2021): identity 7 blocks, order 1 2 4 3 5 has 5.
    Matrix m;
    m.rows = 4;
    m.cols = 5;
    m.a = {{0, 0, 1, 1, 0}, {1, 1, 0, 0, 1}, {0, 1, 0, 1, 0}, {0, 0, 1, 0, 1}};
    const ColumnStore cs(writeInstance(m));
    CHECK_EQ(countBlocks(cs, {0, 1, 2, 3, 4}), 7);
    CHECK_EQ(countBlocks(cs, {0, 1, 3, 2, 4}), 5);
    CHECK_EQ(countBlocks(cs, {4, 3, 0, 2, 1}), 9);
}

TEST(blocks_are_half_the_padded_hamming_sum) {
    for (int t = 0; t < 60; t++) {
        const Matrix m = randomMatrix(randomInt(1, 70), randomInt(1, 30), 0.3);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(m.cols);
        long sum = cs.onesCount(perm.front()) + cs.onesCount(perm.back());  // the zero column at both ends
        for (size_t k = 1; k < perm.size(); k++) sum += cs.hamming(perm[k - 1], perm[k]);
        CHECK_EQ(sum, 2 * countBlocks(cs, perm));
    }
}

TEST(is_permutation) {
    CHECK(isPermutation({2, 0, 1}, 3));
    CHECK(!isPermutation({2, 0, 0}, 3));
    CHECK(!isPermutation({0, 1}, 3));
    CHECK(!isPermutation({0, 1, 3}, 3));
    CHECK(!isPermutation({-1, 0, 1}, 3));
    CHECK(isPermutation({}, 0));
}

TEST(options_are_validated) {
    Options ok;
    validate(ok);
    auto bad = [&](auto mutate) {
        Options o;
        mutate(o);
        CHECK_THROWS(validate(o));
    };
    bad([](Options& o) { o.seed = 0; });
    bad([](Options& o) { o.seed = 2147483648UL; });
    bad([](Options& o) { o.timeLimit = 0; });
    bad([](Options& o) { o.iterations = 0; });
    bad([](Options& o) { o.noImprovement = -1; });
    bad([](Options& o) { o.cities = 4; });
    bad([](Options& o) { o.windowShare = 1.0; });
    bad([](Options& o) { o.windowShare = -0.1; });
    bad([](Options& o) { o.maxTrials = -1; });
}

// ---- Partition into units -----------------------------------------------------------------

TEST(plan_sizes_split_the_city_budget) {
    Plan p = planSizes(100, 21, 0.5);
    CHECK_EQ(p.window, 10);
    CHECK_EQ(p.blocks, 5);  // 1 depot + 10 singletons + 2 * 5 block ends = 21
    p = planSizes(100, 21, 0.0);
    CHECK_EQ(p.window, 0);
    CHECK_EQ(p.blocks, 10);
    p = planSizes(100, 21, 0.99);  // the window never starves the blocks: at least two remain
    CHECK(p.blocks >= 2);
    p = planSizes(20, 21, 0.5);  // the whole instance fits: pure TSP
    CHECK_EQ(p.window, 20);
    CHECK_EQ(p.blocks, 0);
    p = planSizes(21, 21, 0.5);  // one city too many
    CHECK(p.blocks >= 2);
    CHECK_THROWS(planSizes(10, 4, 0.5));
}

TEST(plan_sizes_never_exceed_the_budget) {
    for (int t = 0; t < 2000; t++) {
        const int n = randomInt(0, 500), cities = randomInt(5, 120);
        const double share = std::uniform_real_distribution<double>(0.0, 0.999)(rng());
        const Plan p = planSizes(n, cities, share);
        CHECK(1 + p.window + 2 * p.blocks <= cities);
        CHECK(p.window >= 0 && p.window <= n);
        if (n + 1 <= cities) {
            CHECK_EQ(p.window, n);
            CHECK_EQ(p.blocks, 0);
        } else {
            CHECK(p.blocks >= 2);
        }
    }
}

TEST(sample_cuts_basic_properties) {
    const Matrix m = randomMatrix(10, 30, 0.4);
    const ColumnStore cs(writeInstance(m));
    const std::vector<int> perm = randomPerm(30);
    for (CutRule rule : {CutRule::Weighted, CutRule::Uniform}) {
        cbm_rng r = makeRng(1);
        for (int t = 0; t < 200; t++) {
            const int begin = randomInt(0, 20), end = randomInt(begin + 1, 30);
            const int blocks = randomInt(1, end - begin);
            const std::vector<int> cuts = sampleCuts(cs, perm, begin, end, blocks, rule, r);
            CHECK_EQ(cuts.size(), blocks - 1);
            CHECK(std::is_sorted(cuts.begin(), cuts.end()));
            CHECK(std::adjacent_find(cuts.begin(), cuts.end()) == cuts.end());  // distinct
            for (int c : cuts) CHECK(c > begin && c < end);
        }
        CHECK(sampleCuts(cs, perm, 3, 9, 1, rule, r).empty());
        CHECK_EQ(sampleCuts(cs, perm, 3, 9, 6, rule, r).size(), 5);  // every junction
        CHECK_THROWS(sampleCuts(cs, perm, 3, 9, 7, rule, r));        // more blocks than columns
        CHECK_THROWS(sampleCuts(cs, perm, 3, 9, 0, rule, r));
    }
}

TEST(sample_cuts_is_deterministic) {
    const Matrix m = randomMatrix(10, 40, 0.4);
    const ColumnStore cs(writeInstance(m));
    const std::vector<int> perm = randomPerm(40);
    cbm_rng a = makeRng(7), b = makeRng(7), c = makeRng(8);
    const auto first = sampleCuts(cs, perm, 0, 40, 10, CutRule::Weighted, a);
    CHECK(first == sampleCuts(cs, perm, 0, 40, 10, CutRule::Weighted, b));
    bool differs = false;
    for (int t = 0; t < 20 && !differs; t++) differs = first != sampleCuts(cs, perm, 0, 40, 10, CutRule::Weighted, c);
    CHECK(differs);
}

TEST(weighted_cuts_prefer_weak_junctions_and_uniform_cuts_do_not) {
    // Ten identical columns, then ten identical ones that differ from them in 30 rows:
    // the junction between the groups (position 10) is the only one with a large distance.
    Matrix m;
    m.rows = 40;
    m.cols = 20;
    m.a.assign(40, std::vector<int>(20, 0));
    for (int row = 0; row < 30; row++)
        for (int col = 10; col < 20; col++) m.a[row][col] = 1;
    const ColumnStore cs(writeInstance(m));
    std::vector<int> perm(20);
    std::iota(perm.begin(), perm.end(), 0);
    int weighted = 0, uniform = 0;
    cbm_rng r = makeRng(3);
    for (int t = 0; t < 300; t++) {
        weighted += sampleCuts(cs, perm, 0, 20, 2, CutRule::Weighted, r)[0] == 10;
        uniform += sampleCuts(cs, perm, 0, 20, 2, CutRule::Uniform, r)[0] == 10;
    }
    // Sampling is proportional to the weight: 30 / (30 + 18 * 0.5) = 77% of 300 is about 231 for the
    // weighted rule, against 1/19 = about 16 for the uniform one.
    CHECK(weighted >= 190);
    CHECK(uniform <= 45);
}

static void checkUnits(const std::vector<Unit>& units, int n) {
    CHECK(!units.empty());
    CHECK_EQ(units.front().begin, 0);
    CHECK_EQ(units.back().end, n - 1);
    for (size_t u = 0; u < units.size(); u++) {
        CHECK(units[u].begin <= units[u].end);
        if (u > 0) CHECK_EQ(units[u].begin, units[u - 1].end + 1);
    }
}

TEST(make_units_covers_the_order_and_respects_the_window) {
    for (int t = 0; t < 300; t++) {
        const int n = randomInt(3, 120), cities = randomInt(5, 60);
        const double share = std::uniform_real_distribution<double>(0.0, 0.95)(rng());
        const Matrix m = randomMatrix(6, n, 0.3);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(n);
        const Plan plan = planSizes(n, cities, share);
        const int windowBegin = plan.window > 0 && n > plan.window ? randomInt(0, n - plan.window) : 0;
        cbm_rng r = makeRng(t);
        const std::vector<Unit> units = makeUnits(cs, perm, windowBegin, plan, t % 2 ? CutRule::Weighted : CutRule::Uniform, r);
        checkUnits(units, n);
        const ReducedTsp tsp = buildReducedTsp(perm, units);
        CHECK(tsp.numNodes() <= cities);  // the budget holds whatever n is
        if (plan.blocks == 0) {
            for (const Unit& unit : units) CHECK_EQ(unit.size(), 1);
        } else if (plan.window > 0) {
            // Exactly the window columns are singletons-by-construction: every position of the
            // window is its own unit, and no unit straddles the window's borders.
            for (int pos = windowBegin; pos < windowBegin + plan.window; pos++) {
                bool found = false;
                for (const Unit& unit : units) found |= unit.begin == pos && unit.end == pos;
                CHECK(found);
            }
            int blocksLeft = 0, blocksRight = 0;
            for (const Unit& unit : units) {
                if (unit.end < windowBegin) blocksLeft++;
                if (unit.begin >= windowBegin + plan.window) blocksRight++;
            }
            CHECK(blocksLeft + blocksRight <= plan.blocks);
            if (windowBegin > 0) CHECK(blocksLeft >= 1);
            if (windowBegin + plan.window < n) CHECK(blocksRight >= 1);
        }
    }
    const Matrix m = randomMatrix(4, 10, 0.3);
    const ColumnStore cs(writeInstance(m));
    cbm_rng r = makeRng(1);
    CHECK_THROWS(makeUnits(cs, randomPerm(10), 8, Plan{5, 3}, CutRule::Uniform, r));  // window sticks out
    CHECK_THROWS(makeUnits(cs, randomPerm(10), 0, Plan{4, 0}, CutRule::Uniform, r));  // no blocks, but the window does not cover n
}

// ---- Reduced TSP ----------------------------------------------------------------------------

TEST(reduced_tsp_numbers_cities_by_unit) {
    std::vector<int> perm = {10, 11, 12, 13, 14, 15, 16, 17};
    const std::vector<Unit> units = {{0, 1}, {2, 2}, {3, 5}, {6, 7}};
    const ReducedTsp tsp = buildReducedTsp(perm, units);
    CHECK_EQ(tsp.numNodes(), 8);  // depot + 2 + 1 + 2 + 2
    CHECK((tsp.nodeColumn == std::vector<int>{-1, 10, 11, 12, 13, 15, 16, 17}));
    CHECK((tsp.nodeUnit == std::vector<int>{-1, 0, 0, 1, 2, 2, 3, 3}));
    CHECK((tsp.firstNode == std::vector<int>{1, 3, 4, 6}));
    CHECK((tsp.lastNode == std::vector<int>{2, 3, 5, 7}));
}

TEST(distances_are_hamming_with_a_zero_depot) {
    for (int t = 0; t < 30; t++) {
        const Matrix m = randomMatrix(randomInt(1, 70), 12, 0.4);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(12);
        const ReducedTsp tsp = buildReducedTsp(perm, randomUnits(12, 4));
        for (int a = 0; a < tsp.numNodes(); a++)
            for (int b = 0; b < tsp.numNodes(); b++) {
                int expected = 0;
                for (int row = 0; row < m.rows; row++) {
                    const int va = a == 0 ? 0 : m.a[row][tsp.nodeColumn[a]], vb = b == 0 ? 0 : m.a[row][tsp.nodeColumn[b]];
                    expected += va != vb;
                }
                CHECK_EQ(distance(cs, tsp, a, b), expected);
                CHECK_EQ(distance(cs, tsp, a, b), distance(cs, tsp, b, a));
            }
    }
}

TEST(the_identity_cycle_decodes_to_the_current_order_and_its_cost) {
    for (int t = 0; t < 100; t++) {
        const int n = randomInt(3, 40);
        const Matrix m = randomMatrix(randomInt(2, 12), n, 0.35);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(n);
        const ReducedTsp tsp = buildReducedTsp(perm, randomUnits(n, randomInt(1, std::min(n, 8))));
        std::vector<int> tour(tsp.numNodes());
        std::iota(tour.begin(), tour.end(), 0);
        std::vector<int> out;
        CHECK(decodeTour(tsp, perm, tour, out));
        CHECK(out == perm);
        CHECK_EQ(predictedBlocks(cs, tsp, perm, tour), countBlocks(cs, perm));
    }
}

TEST(decode_tour_handcrafted) {
    const std::vector<int> perm = {0, 1, 2, 3, 4, 5, 6, 7};
    const ReducedTsp tsp = buildReducedTsp(perm, {{0, 1}, {2, 2}, {3, 5}, {6, 7}});  // nodes 1,2 | 3 | 4,5 | 6,7
    std::vector<int> out;
    CHECK(decodeTour(tsp, perm, {0, 6, 7, 5, 4, 3, 1, 2}, out));
    CHECK((out == std::vector<int>{6, 7, 5, 4, 3, 2, 0, 1}));  // block 3, block 2 flipped, singleton, block 0
    CHECK(decodeTour(tsp, perm, {0, 2, 1, 3, 4, 5, 7, 6}, out));  // the cycle read the other way round
    CHECK((out == std::vector<int>{1, 0, 2, 3, 4, 5, 7, 6}));
    CHECK(decodeTour(tsp, perm, {5, 4, 3, 1, 2, 0, 6, 7}, out));  // the same cycle as the first, rotated
    CHECK((out == std::vector<int>{6, 7, 5, 4, 3, 2, 0, 1}));
    // Tours that must be rejected.
    CHECK(!decodeTour(tsp, perm, {0, 6, 5, 7, 4, 3, 1, 2}, out));  // a block's ends are separated
    CHECK(!decodeTour(tsp, perm, {0, 6, 7, 5, 4, 3, 1, 1}, out));  // repeated city
    CHECK(!decodeTour(tsp, perm, {0, 6, 7, 5, 4, 3, 1}, out));     // missing city
    CHECK(!decodeTour(tsp, perm, {0, 6, 7, 5, 4, 3, 1, 8}, out));  // city out of range
    CHECK(!decodeTour(tsp, perm, {0, 6, 7, 5, 3, 4, 1, 2}, out));  // blocks must be entered through an end: 3 then 4 splits {4,5}
    CHECK(!decodeTour(tsp, perm, {}, out));
}

// The central identity: for ANY arrangement of the units (any order, any flips) the
// number of blocks of the rebuilt order equals the one computed from the TSP alone.
TEST(predicted_blocks_equal_the_recount_for_random_arrangements) {
    for (int t = 0; t < 400; t++) {
        const int n = randomInt(4, 30);
        const Matrix m = randomMatrix(randomInt(2, 70), n, 0.35);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(n);
        const int cities = randomInt(5, n + 4);
        const Plan plan = planSizes(n, cities, std::uniform_real_distribution<double>(0.0, 0.9)(rng()));
        const int windowBegin = plan.window > 0 && n > plan.window ? randomInt(0, n - plan.window) : 0;
        cbm_rng r = makeRng(t);
        const ReducedTsp tsp = buildReducedTsp(perm, makeUnits(cs, perm, windowBegin, plan, CutRule::Weighted, r));

        std::vector<int> unitOrder(tsp.units.size());
        std::iota(unitOrder.begin(), unitOrder.end(), 0);
        std::shuffle(unitOrder.begin(), unitOrder.end(), rng());
        std::vector<bool> flip(tsp.units.size());
        for (size_t u = 0; u < flip.size(); u++) flip[u] = randomInt(0, 1) == 1;
        const Arrangement arrangement = arrange(tsp, perm, unitOrder, flip);

        std::vector<int> out;
        CHECK(decodeTour(tsp, perm, arrangement.tour, out));
        CHECK(out == arrangement.expected);
        CHECK_EQ(blocksDense(m, out), predictedBlocks(cs, tsp, perm, arrangement.tour));
        CHECK_EQ(countBlocks(cs, out), predictedBlocks(cs, tsp, perm, arrangement.tour));

        std::vector<int> reversedTour(arrangement.tour.rbegin(), arrangement.tour.rend());
        std::vector<int> reversedOut;
        CHECK(decodeTour(tsp, perm, reversedTour, reversedOut));
        CHECK((reversedOut == std::vector<int>(out.rbegin(), out.rend())));
        CHECK_EQ(predictedBlocks(cs, tsp, perm, reversedTour), predictedBlocks(cs, tsp, perm, arrangement.tour));
    }
}

TEST(the_budget_and_the_identities_hold_on_a_huge_instance) {
    // 200 000 columns: the TSP must stay within the city budget and still be exact.
    const int n = 200000, rows = 64;
    const std::string path = freshPath("huge");
    {
        std::ofstream out(path);
        out << rows << ' ' << n << '\n';
        std::vector<std::vector<int>> byRow(rows);
        for (int c = 1; c <= n; c++)
            for (int row = 0; row < rows; row++)
                if (randomInt(0, 19) == 0) byRow[row].push_back(c);
        for (const auto& row : byRow) {
            out << row.size();
            for (int c : row) out << ' ' << c;
            out << '\n';
        }
    }
    const auto start = std::chrono::steady_clock::now();
    const ColumnStore cs(path);
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    const int cities = 300;
    const Plan plan = planSizes(n, cities, 0.5);
    cbm_rng r = makeRng(5);
    const ReducedTsp tsp = buildReducedTsp(perm, makeUnits(cs, perm, randomInt(0, n - plan.window), plan, CutRule::Weighted, r));
    CHECK(tsp.numNodes() <= cities);
    std::vector<int> unitOrder(tsp.units.size());
    std::iota(unitOrder.begin(), unitOrder.end(), 0);
    std::shuffle(unitOrder.begin(), unitOrder.end(), rng());
    std::vector<bool> flip(tsp.units.size());
    for (size_t u = 0; u < flip.size(); u++) flip[u] = randomInt(0, 1) == 1;
    const Arrangement arrangement = arrange(tsp, perm, unitOrder, flip);
    std::vector<int> out;
    CHECK(decodeTour(tsp, perm, arrangement.tour, out));
    CHECK_EQ(countBlocks(cs, out), predictedBlocks(cs, tsp, perm, arrangement.tour));
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    CHECK(seconds < 30.0);  // loading + one iteration's bookkeeping: nothing quadratic in n
}

// ---- With LKH --------------------------------------------------------------------------------

namespace {

std::string lkhWorkDir() {
    const std::string dir = freshPath("work");
    fs::create_directories(dir);
    return dir;
}

// Best number of blocks over every order of the units and every flip of every block.
long bruteForceBest(const ColumnStore& cs, const std::vector<int>& perm, const ReducedTsp& tsp) {
    const int p = static_cast<int>(tsp.units.size());
    std::vector<int> order(p);
    std::iota(order.begin(), order.end(), 0);
    long best = std::numeric_limits<long>::max();
    do {
        for (long mask = 0; mask < (1L << p); mask++) {
            std::vector<bool> flip(p);
            for (int u = 0; u < p; u++) flip[u] = (mask >> u) & 1;
            best = std::min(best, countBlocks(cs, arrange(tsp, perm, order, flip).expected));
        }
    } while (std::next_permutation(order.begin(), order.end()));
    return best;
}

long bruteForceOptimum(const ColumnStore& cs, int n) {
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    long best = std::numeric_limits<long>::max();
    do best = std::min(best, countBlocks(cs, perm));
    while (std::next_permutation(perm.begin(), perm.end()));
    return best;
}

}  // namespace

// The TSP over the ends of the units finds the best of ALL the 2^p * p! rearrangements.
TEST(lkh_on_the_reduced_tsp_finds_the_best_rearrangement) {
    requireLkh();
    const std::string work = lkhWorkDir();
    for (int t = 0; t < 40; t++) {
        const int n = randomInt(6, 9), parts = randomInt(2, 5);
        const Matrix m = randomMatrix(randomInt(3, 8), n, 0.4);
        const ColumnStore cs(writeInstance(m));
        const std::vector<int> perm = randomPerm(n);
        const ReducedTsp tsp = buildReducedTsp(perm, randomUnits(n, parts));
        writeProblem(cs, tsp, work + "/problem.tsp");
        writeInitialTour(tsp, work + "/initial.tour");
        const LkhOutcome lkh = runLkh(lkhPath(), work, tsp.numNodes(), 1 + t, 20.0, 0);
        std::vector<int> out;
        CHECK(decodeTour(tsp, perm, lkh.tour, out));
        CHECK_EQ(countBlocks(cs, out), predictedBlocks(cs, tsp, perm, lkh.tour));
        CHECK_EQ(countBlocks(cs, out), bruteForceBest(cs, perm, tsp));
        CHECK(countBlocks(cs, out) <= countBlocks(cs, perm));  // started from the current arrangement
    }
}

TEST(a_window_over_every_column_solves_tiny_instances_to_optimality) {
    requireLkh();
    const std::string work = lkhWorkDir();
    for (int t = 0; t < 12; t++) {
        const int n = randomInt(5, 7);
        const Matrix m = randomMatrix(randomInt(3, 7), n, 0.4);
        const ColumnStore cs(writeInstance(m));
        for (InitMode init : {InitMode::Identity, InitMode::Greedy}) {
            Options opt;
            opt.lkhPath = lkhPath();
            opt.cities = 50;  // n + 1 <= cities: every column is a singleton, the TSP is the whole instance
            opt.iterations = 2;
            opt.init = init;
            opt.seed = 1 + t;
            const Result res = solve(cs, opt, work);
            CHECK_EQ(res.plan.window, n);
            CHECK_EQ(res.bestBlocks, bruteForceOptimum(cs, n));
            CHECK(isPermutation(res.permutation, n));
            CHECK_EQ(countBlocks(cs, res.permutation), res.bestBlocks);
        }
    }
}

TEST(solve_keeps_its_invariants) {
    requireLkh();
    const std::string work = lkhWorkDir();
    const Matrix m = randomMatrix(15, 60, 0.25);
    const ColumnStore cs(writeInstance(m));
    for (CutRule rule : {CutRule::Weighted, CutRule::Uniform}) {
        for (bool acceptEqual : {false, true}) {
            Options opt;
            opt.lkhPath = lkhPath();
            opt.cities = 14;  // window 6 + 3 blocks
            opt.iterations = 40;
            opt.cutRule = rule;
            opt.acceptEqual = acceptEqual;
            const Result res = solve(cs, opt, work);
            CHECK_EQ(res.stopReason == "iterations", true);
            CHECK_EQ(res.iterations, 40);
            CHECK(isPermutation(res.permutation, 60));
            CHECK_EQ(countBlocks(cs, res.permutation), res.bestBlocks);
            CHECK_EQ(blocksDense(m, res.permutation), res.bestBlocks);
            CHECK(res.bestBlocks <= res.initialBlocks);
            CHECK(res.maxCitiesUsed <= 14);
            CHECK_EQ(res.invalidTours, 0);
            CHECK_EQ(res.worseResults, 0);  // LKH starts from the current arrangement
            CHECK_EQ(res.lkhCalls, 40);
            // Every iteration ends in exactly one outcome.
            CHECK_EQ(res.improvements + res.equalResults + res.worseResults + res.invalidTours, res.iterations);
            if (!acceptEqual) CHECK(res.equalResults + res.improvements > 0);
            // Timing: every part is non-negative, LKH is where the time goes, and the parts fit in the total.
            const Timing& tm = res.timing;
            CHECK(tm.init >= 0 && tm.units >= 0 && tm.write >= 0 && tm.lkh > 0 && tm.decode >= 0);
            CHECK(tm.init + tm.units + tm.write + tm.lkh + tm.decode <= res.elapsed + 1e-3);
            CHECK(res.elapsed < 30.0);
            // Best-solution bookkeeping and the mean TSP size.
            CHECK_EQ(res.iterationToBest, res.history.back().iteration);
            CHECK(res.timeToBest == res.history.back().elapsed);
            CHECK(res.timeToBest <= res.elapsed);
            CHECK(res.meanCities > 0 && res.meanCities <= res.maxCitiesUsed);
            CHECK_EQ(res.improvements + 1, static_cast<long>(res.history.size()));
            CHECK_EQ(res.history.front().blocks, res.initialBlocks);
            CHECK_EQ(res.history.back().blocks, res.bestBlocks);
            for (size_t k = 1; k < res.history.size(); k++) {
                CHECK(res.history[k].blocks < res.history[k - 1].blocks);  // strictly better every time
                CHECK(res.history[k].iteration > res.history[k - 1].iteration);
            }
        }
    }
}

TEST(solve_is_deterministic_and_the_seed_matters) {
    requireLkh();
    const std::string work = lkhWorkDir();
    const Matrix m = randomMatrix(15, 60, 0.25);
    const ColumnStore cs(writeInstance(m));
    Options opt;
    opt.lkhPath = lkhPath();
    opt.cities = 14;
    opt.iterations = 25;
    opt.seed = 5;
    const Result a = solve(cs, opt, work), b = solve(cs, opt, work);
    CHECK(a.permutation == b.permutation);
    CHECK_EQ(a.bestBlocks, b.bestBlocks);
    opt.seed = 6;
    opt.init = InitMode::Identity;
    const Result c = solve(cs, opt, work);
    CHECK(c.permutation != a.permutation);
}

TEST(solve_stops_for_each_stopping_rule) {
    requireLkh();
    const std::string work = lkhWorkDir();
    const Matrix m = randomMatrix(12, 50, 0.25);
    const ColumnStore cs(writeInstance(m));
    Options opt;
    opt.lkhPath = lkhPath();
    opt.cities = 12;

    opt.iterations = 7;
    Result res = solve(cs, opt, work);
    CHECK_EQ(res.stopReason == "iterations", true);
    CHECK_EQ(res.iterations, 7);

    opt.iterations = 100000;
    opt.noImprovement = 5;
    res = solve(cs, opt, work);
    CHECK_EQ(res.stopReason == "no_improvement", true);
    const long lastImprovement = res.history.back().iteration;
    CHECK_EQ(res.iterations, lastImprovement + 5);  // exactly 5 iterations after the last improvement

    opt.noImprovement = 0;
    opt.timeLimit = 0.4;
    const auto start = std::chrono::steady_clock::now();
    res = solve(cs, opt, work);
    CHECK_EQ(res.stopReason == "time_limit", true);
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() < 5.0);
}

TEST(trivial_instances_do_not_break_the_search) {
    requireLkh();
    const std::string work = lkhWorkDir();
    for (int n : {1, 2, 3, 4}) {
        const Matrix m = randomMatrix(3, n, 0.6);
        const ColumnStore cs(writeInstance(m));
        Options opt;
        opt.lkhPath = lkhPath();
        opt.iterations = 3;
        const Result res = solve(cs, opt, work);
        CHECK(isPermutation(res.permutation, n));
        CHECK_EQ(res.bestBlocks, bruteForceOptimum(cs, n));
    }
}

// ---- Runner ----------------------------------------------------------------------------------

int main() {
    int passed = 0, failed = 0, skipped = 0;
    for (const Test& test : registry()) {
        try {
            test.fn();
            std::cout << "PASS  " << test.name << '\n';
            passed++;
        } catch (const Skip& skip) {
            std::cout << "SKIP  " << test.name << " (" << skip.why << ")\n";
            skipped++;
        } catch (const std::exception& e) {
            std::cout << "FAIL  " << test.name << ": " << e.what() << '\n';
            failed++;
        }
    }
    std::cout << passed << " passed, " << failed << " failed, " << skipped << " skipped\n";
    return failed == 0 ? 0 : 1;
}
