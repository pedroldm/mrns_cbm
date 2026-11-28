#include "mrns.hpp"

#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "../lkh_common/lkh_params.h"
#include "../lkh_common/spawn.h"

namespace fs = std::filesystem;

namespace mrns {

namespace {

// Uniform in the open interval (0, 1).
double uniform01(cbm_rng& rng) { return ((cbm_rng_next(&rng) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

double secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// Appends the units of one region [begin, end) cut into (at most) `wanted` blocks.
void addRegion(const ColumnStore& cs, const std::vector<int>& perm, int begin, int end, int wanted, CutRule rule, cbm_rng& rng,
               std::vector<Unit>& units) {
    const int length = end - begin;
    if (length <= 0) return;
    const int numBlocks = std::clamp(wanted, 1, length);
    int start = begin;
    for (int cut : sampleCuts(cs, perm, begin, end, numBlocks, rule, rng)) {
        units.push_back({start, cut - 1});
        start = cut;
    }
    units.push_back({start, end - 1});
}

}  // namespace

void validate(const Options& opt) {
    auto fail = [](const std::string& message) { throw std::runtime_error(message); };
    if (opt.seed == 0 || opt.seed > 2147483647UL) fail("seed must be in [1, 2^31 - 1]");
    if (!(opt.timeLimit > 0)) fail("timeLimit must be > 0");
    if (opt.iterations < 1) fail("iterations must be >= 1");
    if (opt.noImprovement < 0) fail("noImprovement must be >= 0");
    if (opt.cities < 5) fail("cities must be >= 5");
    if (!(opt.windowShare >= 0.0 && opt.windowShare < 1.0)) fail("windowShare must be in [0, 1)");
    if (opt.maxTrials < 0) fail("maxTrials must be >= 0");
}

// ---- Evaluation --------------------------------------------------------------

long countBlocks(const ColumnStore& cs, const std::vector<int>& perm) {
    if (perm.empty()) return 0;
    long blocks = cs.onesCount(perm[0]);
    for (size_t k = 1; k < perm.size(); k++) blocks += cs.zerosToOnes(perm[k - 1], perm[k]);
    return blocks;
}

bool isPermutation(const std::vector<int>& perm, int n) {
    if (static_cast<int>(perm.size()) != n) return false;
    std::vector<char> seen(n, 0);
    for (int c : perm) {
        if (c < 0 || c >= n || seen[c]) return false;
        seen[c] = 1;
    }
    return true;
}

// ---- Partition into units ------------------------------------------------------

Plan planSizes(int n, int cities, double windowShare) {
    if (n < 0 || cities < 5) throw std::invalid_argument("planSizes: need n >= 0 and cities >= 5");
    if (n + 1 <= cities) return {n, 0};
    // At least two blocks are always left (one on each side of the window).
    int window = std::min(static_cast<int>(std::floor(windowShare * (cities - 1))), cities - 5);
    window = std::max(window, 0);
    return {window, (cities - 1 - window) / 2};
}

std::vector<int> sampleCuts(const ColumnStore& cs, const std::vector<int>& perm, int begin, int end, int numBlocks, CutRule rule, cbm_rng& rng) {
    const int junctions = end - begin - 1;  // positions begin + 1 .. end - 1
    const int wanted = numBlocks - 1;
    if (begin < 0 || end > static_cast<int>(perm.size()) || wanted < 0 || wanted > std::max(junctions, 0))
        throw std::invalid_argument("sampleCuts: cannot cut the region into that many blocks");
    std::vector<int> cuts;
    if (wanted == 0) return cuts;
    if (wanted == junctions) {
        for (int pos = begin + 1; pos < end; pos++) cuts.push_back(pos);
        return cuts;
    }
    // Efraimidis-Spirakis weighted sampling without replacement: key = log(u) / w, keep the largest.
    std::vector<std::pair<double, int>> keyed;
    keyed.reserve(junctions);
    for (int pos = begin + 1; pos < end; pos++) {
        double weight = 1.0;
        if (rule == CutRule::Weighted) {
            const int h = cs.hamming(perm[pos - 1], perm[pos]);
            weight = h > 0 ? h : 0.5;  // identical columns: keep a small positive chance
        }
        keyed.push_back({std::log(uniform01(rng)) / weight, pos});
    }
    std::partial_sort(keyed.begin(), keyed.begin() + wanted, keyed.end(), [](const auto& a, const auto& b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    });
    for (int k = 0; k < wanted; k++) cuts.push_back(keyed[k].second);
    std::sort(cuts.begin(), cuts.end());
    return cuts;
}

std::vector<Unit> makeUnits(const ColumnStore& cs, const std::vector<int>& perm, int windowBegin, const Plan& plan, CutRule rule, cbm_rng& rng) {
    const int n = static_cast<int>(perm.size());
    std::vector<Unit> units;
    if (plan.blocks == 0) {
        if (plan.window != n) throw std::invalid_argument("makeUnits: a plan without blocks must cover every column with the window");
        for (int pos = 0; pos < n; pos++) units.push_back({pos, pos});
        return units;
    }
    if (plan.window == 0) {  // no fine window: the whole order is cut into blocks
        addRegion(cs, perm, 0, n, plan.blocks, rule, rng, units);
        return units;
    }
    if (windowBegin < 0 || windowBegin + plan.window > n) throw std::invalid_argument("makeUnits: window outside the order");
    const int left = windowBegin, right = n - windowBegin - plan.window;
    int blocksLeft = 0, blocksRight = 0;
    if (left > 0 && right > 0) {
        blocksLeft = std::clamp(static_cast<int>(std::llround(plan.blocks * static_cast<double>(left) / (left + right))), 1, plan.blocks - 1);
        blocksRight = plan.blocks - blocksLeft;
    } else if (left > 0) {
        blocksLeft = plan.blocks;
    } else {
        blocksRight = plan.blocks;
    }
    addRegion(cs, perm, 0, left, blocksLeft, rule, rng, units);
    for (int pos = windowBegin; pos < windowBegin + plan.window; pos++) units.push_back({pos, pos});
    addRegion(cs, perm, windowBegin + plan.window, n, blocksRight, rule, rng, units);
    return units;
}

// ---- Reduced TSP -------------------------------------------------------------------

ReducedTsp buildReducedTsp(const std::vector<int>& perm, const std::vector<Unit>& units) {
    ReducedTsp tsp;
    tsp.units = units;
    tsp.nodeColumn.push_back(-1);
    tsp.nodeUnit.push_back(-1);
    for (size_t u = 0; u < units.size(); u++) {
        const Unit& unit = units[u];
        const int first = tsp.numNodes();
        tsp.nodeColumn.push_back(perm[unit.begin]);
        tsp.nodeUnit.push_back(static_cast<int>(u));
        int last = first;
        if (unit.size() > 1) {
            last = tsp.numNodes();
            tsp.nodeColumn.push_back(perm[unit.end]);
            tsp.nodeUnit.push_back(static_cast<int>(u));
        }
        tsp.firstNode.push_back(first);
        tsp.lastNode.push_back(last);
    }
    return tsp;
}

int distance(const ColumnStore& cs, const ReducedTsp& tsp, int a, int b) {
    if (a == b) return 0;
    const int colA = tsp.nodeColumn[a], colB = tsp.nodeColumn[b];
    if (colA < 0) return cs.onesCount(colB);
    if (colB < 0) return cs.onesCount(colA);
    return cs.hamming(colA, colB);
}

void writeProblem(const ColumnStore& cs, const ReducedTsp& tsp, const std::string& path) {
    const int n = tsp.numNodes();
    std::ofstream out(path);
    out << "NAME : mrns\nTYPE : TSP\nDIMENSION : " << n << "\nEDGE_WEIGHT_TYPE : EXPLICIT\nEDGE_WEIGHT_FORMAT : UPPER_ROW\nEDGE_WEIGHT_SECTION\n";
    for (int i = 0; i + 1 < n; i++)
        for (int j = i + 1; j < n; j++) out << distance(cs, tsp, i, j) << (j + 1 < n ? ' ' : '\n');
    out << "FIXED_EDGES_SECTION\n";
    for (size_t u = 0; u < tsp.units.size(); u++)
        if (tsp.firstNode[u] != tsp.lastNode[u]) out << tsp.firstNode[u] + 1 << ' ' << tsp.lastNode[u] + 1 << '\n';
    out << "-1\nEOF\n";
    if (!out) throw std::runtime_error("cannot write " + path + " (disk full?)");
}

void writeInitialTour(const ReducedTsp& tsp, const std::string& path) {
    const int n = tsp.numNodes();
    std::ofstream out(path);
    out << "NAME : initial\nTYPE : TOUR\nDIMENSION : " << n << "\nTOUR_SECTION\n";
    for (int node = 1; node <= n; node++) out << node << '\n';
    out << "-1\nEOF\n";
    if (!out) throw std::runtime_error("cannot write " + path);
}

bool decodeTour(const ReducedTsp& tsp, const std::vector<int>& perm, const std::vector<int>& tour, std::vector<int>& out) {
    const int numNodes = tsp.numNodes();
    if (static_cast<int>(tour.size()) != numNodes) return false;
    std::vector<char> seen(numNodes, 0);
    for (int node : tour) {
        if (node < 0 || node >= numNodes || seen[node]) return false;
        seen[node] = 1;
    }
    const size_t depot = std::find(tour.begin(), tour.end(), 0) - tour.begin();
    std::vector<int> path;  // the cities after the depot, in tour order
    path.reserve(numNodes - 1);
    for (int k = 1; k < numNodes; k++) path.push_back(tour[(depot + k) % numNodes]);

    out.clear();
    out.reserve(perm.size());
    for (size_t i = 0; i < path.size();) {
        const int node = path[i];
        const int u = tsp.nodeUnit[node];
        const Unit& unit = tsp.units[u];
        if (unit.size() == 1) {
            out.push_back(perm[unit.begin]);
            i++;
            continue;
        }
        if (i + 1 >= path.size()) return false;
        const int next = path[i + 1];
        if (node == tsp.firstNode[u] && next == tsp.lastNode[u]) {
            for (int pos = unit.begin; pos <= unit.end; pos++) out.push_back(perm[pos]);
        } else if (node == tsp.lastNode[u] && next == tsp.firstNode[u]) {
            for (int pos = unit.end; pos >= unit.begin; pos--) out.push_back(perm[pos]);
        } else {
            return false;
        }
        i += 2;
    }
    return isPermutation(out, static_cast<int>(perm.size()));
}

long predictedBlocks(const ColumnStore& cs, const ReducedTsp& tsp, const std::vector<int>& perm, const std::vector<int>& tour) {
    const int numNodes = tsp.numNodes();
    long cycle = 0;
    for (int k = 0; k < numNodes; k++) cycle += distance(cs, tsp, tour[k], tour[(k + 1) % numNodes]);
    long fixedEdges = 0, inside = 0;
    for (size_t u = 0; u < tsp.units.size(); u++) {
        const Unit& unit = tsp.units[u];
        if (unit.size() == 1) continue;
        fixedEdges += distance(cs, tsp, tsp.firstNode[u], tsp.lastNode[u]);
        for (int pos = unit.begin + 1; pos <= unit.end; pos++) inside += cs.hamming(perm[pos - 1], perm[pos]);
    }
    const long twice = cycle - fixedEdges + inside;
    if (twice % 2 != 0) throw std::logic_error("predictedBlocks: the padded Hamming sum is odd");
    return twice / 2;
}

// ---- LKH -------------------------------------------------------------------------------

LkhOutcome runLkh(const std::string& lkhPath, const std::string& workDir, int numNodes, uint32_t seed, double timeLimit, int maxTrials) {
    const std::string tspFile = workDir + "/problem.tsp", parFile = workDir + "/problem.par", tourFile = workDir + "/problem.tour";
    const std::string initialFile = workDir + "/initial.tour", logFile = workDir + "/lkh.log";
    {
        std::ofstream par(parFile);
        par << "PROBLEM_FILE = " << tspFile << "\nTOUR_FILE = " << tourFile << "\nINITIAL_TOUR_FILE = " << initialFile << "\n"
            << "MOVE_TYPE = " << CBM_LKH_MOVE_TYPE << "\nPATCHING_C = " << CBM_LKH_PATCHING_C << "\nPATCHING_A = " << CBM_LKH_PATCHING_A << "\n"
            << "RUNS = 1\nSEED = " << seed << "\nTIME_LIMIT = " << timeLimit << "\nTRACE_LEVEL = 1\n";
        if (maxTrials > 0) par << "MAX_TRIALS = " << maxTrials << "\n";
        if (!par) throw std::runtime_error("cannot write " + parFile);
    }
    std::remove(logFile.c_str());  // cbm_run appends
    std::remove(tourFile.c_str());
    std::string exe = lkhPath, parArg = parFile;
    char* argv[] = {exe.data(), parArg.data(), nullptr};
    const int status = cbm_run(argv, logFile.c_str());
    if (status != 0) throw std::runtime_error("LKH exited with status " + std::to_string(status) + "; see " + logFile);

    LkhOutcome outcome;
    {
        std::ifstream log(logFile);
        for (std::string line; std::getline(log, line);)
            if (line.find("Time limit exceeded") != std::string::npos) outcome.timeLimitHit = true;
    }
    std::ifstream in(tourFile);
    if (!in) return outcome;
    std::vector<int> nodes;
    std::string line;
    bool inSection = false;
    while (std::getline(in, line)) {
        if (!inSection) {
            inSection = line == "TOUR_SECTION";
            continue;
        }
        std::istringstream iss(line);
        int node;
        bool done = false;
        while (iss >> node) {
            if (node == -1) {
                done = true;
                break;
            }
            nodes.push_back(node - 1);
        }
        if (done) break;
    }
    if (static_cast<int>(nodes.size()) == numNodes) outcome.tour = nodes;
    return outcome;
}

// ---- Search ----------------------------------------------------------------------------------

std::vector<int> initialSolution(const ColumnStore& cs, InitMode mode, cbm_rng& rng) {
    const int n = cs.cols();
    std::vector<int> perm;
    perm.reserve(n);
    if (mode == InitMode::Identity || n == 0) {
        perm.resize(n);
        std::iota(perm.begin(), perm.end(), 0);
        return perm;
    }
    // Nearest neighbour on the cost of the seam (columns opened at it), O(n^2).
    std::vector<char> visited(n, 0);
    int current = static_cast<int>(cbm_rng_next(&rng) % static_cast<uint64_t>(n));
    visited[current] = 1;
    perm.push_back(current);
    while (static_cast<int>(perm.size()) < n) {
        int best = -1, bestCost = std::numeric_limits<int>::max();
        for (int c = 0; c < n; c++) {
            if (visited[c]) continue;
            const int cost = cs.zerosToOnes(current, c);
            if (cost < bestCost) {
                bestCost = cost;
                best = c;
            }
        }
        visited[best] = 1;
        perm.push_back(best);
        current = best;
    }
    return perm;
}

Result solve(const ColumnStore& cs, const Options& opt, const std::string& workDir) {
    validate(opt);
    const auto start = std::chrono::steady_clock::now();
    const int n = cs.cols();
    Result res;
    cbm_rng rng;
    rng.state = cbm_splitmix64(opt.seed);

    std::vector<int> perm = initialSolution(cs, opt.init, rng);
    res.timing.init = secondsSince(start);
    long cost = countBlocks(cs, perm);
    res.initialBlocks = cost;
    res.history.push_back({0, cost, secondsSince(start)});
    res.plan = planSizes(n, opt.cities, opt.windowShare);

    long sinceImprovement = 0;
    long totalCities = 0;
    if (n < 3) {
        res.stopReason = "trivial";
    } else {
        for (long iter = 1;; iter++) {
            const double elapsed = secondsSince(start);
            if (elapsed >= opt.timeLimit) {
                res.stopReason = "time_limit";
                break;
            }
            if (iter > opt.iterations) {
                res.stopReason = "iterations";
                break;
            }
            if (opt.noImprovement > 0 && sinceImprovement >= opt.noImprovement) {
                res.stopReason = "no_improvement";
                break;
            }
            res.iterations = iter;

            const auto unitsStart = std::chrono::steady_clock::now();
            const int windowBegin = res.plan.window > 0 && n > res.plan.window ? static_cast<int>(cbm_rng_next(&rng) % static_cast<uint64_t>(n - res.plan.window + 1)) : 0;
            const std::vector<Unit> units = makeUnits(cs, perm, windowBegin, res.plan, opt.cutRule, rng);
            const ReducedTsp tsp = buildReducedTsp(perm, units);
            res.maxCitiesUsed = std::max(res.maxCitiesUsed, tsp.numNodes());
            totalCities += tsp.numNodes();
            res.timing.units += secondsSince(unitsStart);

            const auto writeStart = std::chrono::steady_clock::now();
            writeProblem(cs, tsp, workDir + "/problem.tsp");
            writeInitialTour(tsp, workDir + "/initial.tour");
            res.timing.write += secondsSince(writeStart);
            const auto lkhStart = std::chrono::steady_clock::now();
            const LkhOutcome lkh = runLkh(opt.lkhPath, workDir, tsp.numNodes(), cbm_derive_seed(opt.seed, static_cast<uint64_t>(iter)),
                                          std::max(0.001, opt.timeLimit - elapsed), opt.maxTrials);
            res.timing.lkh += secondsSince(lkhStart);
            res.lkhCalls++;
            if (lkh.timeLimitHit) res.lkhTimeLimitHits++;

            const auto decodeStart = std::chrono::steady_clock::now();
            std::vector<int> candidate;
            if (!decodeTour(tsp, perm, lkh.tour, candidate)) {
                res.invalidTours++;
                sinceImprovement++;
                res.timing.decode += secondsSince(decodeStart);
                continue;
            }
            const long newCost = countBlocks(cs, candidate);
            const long predicted = predictedBlocks(cs, tsp, perm, lkh.tour);
            if (newCost != predicted)
                throw std::logic_error("iteration " + std::to_string(iter) + ": cost predicted from the TSP (" + std::to_string(predicted) +
                                       ") differs from the recount (" + std::to_string(newCost) + ")");
            if (newCost < cost) {
                perm = std::move(candidate);
                cost = newCost;
                res.improvements++;
                sinceImprovement = 0;
                res.history.push_back({iter, cost, secondsSince(start)});
            } else {
                sinceImprovement++;
                if (newCost > cost) res.worseResults++;
                else res.equalResults++;
                if (opt.acceptEqual && newCost == cost) perm = std::move(candidate);
            }
            res.timing.decode += secondsSince(decodeStart);
        }
    }
    res.meanCities = res.iterations > 0 ? static_cast<double>(totalCities) / res.iterations : 0.0;
    res.iterationToBest = res.history.back().iteration;
    res.timeToBest = res.history.back().elapsed;
    res.permutation = perm;
    res.bestBlocks = cost;
    res.elapsed = secondsSince(start);
    return res;
}

}  // namespace mrns
