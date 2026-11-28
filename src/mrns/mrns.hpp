// MRNS: Mixed-Resolution Neighborhood Search for consecutive block minimization (CBM).
//
// One iteration cuts the current column order into "units": contiguous segments
// of columns. A fine WINDOW of columns, each its own unit (a singleton), gives
// column-level resolution; everywhere else the order is cut into coarse BLOCKS
// that stay intact (as in ENS / ILS). A TSP is built with one city per singleton
// and two cities (first and last column) per block, plus a depot (a column of
// zeros), with Hamming distances and a fixed edge between the two ends of every
// block. Solving it reorders the units and may flip the blocks.
//
// Why this is exact (see tests): for ANY column order, the number of 1-blocks is
// half the sum of Hamming distances between adjacent columns, with a zero column
// at both ends. Inside a block the adjacent pairs never change, so the tour
// length differs from twice the cost only by a constant.
//
// The TSP has at most `cities` nodes no matter how large the instance is: for a
// huge instance the blocks simply get longer.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "../lkh_common/seed.h"
#include "../lkh_common/column_store.hpp"

namespace mrns {

enum class CutRule { Weighted, Uniform };  // where blocks are cut outside the window
enum class InitMode { Greedy, Identity };  // starting column order

struct Options {
    std::string filePath, outputPath, lkhPath, workDir;
    unsigned long seed = 1;
    double timeLimit = 3600.0;   // seconds, checked between iterations; also caps every LKH call
    long iterations = 1000;      // maximum number of iterations
    long noImprovement = 0;      // stop after this many iterations without improvement (0 = off)
    int cities = 1000;           // maximum number of TSP nodes per iteration (>= 5)
    double windowShare = 0.5;    // share of the city budget spent on the fine window, in [0, 1)
    CutRule cutRule = CutRule::Weighted;
    InitMode init = InitMode::Greedy;  // greedy is O(n^2): use identity on huge instances
    bool acceptEqual = false;    // also accept a different arrangement of equal cost
    int maxTrials = 0;           // LKH MAX_TRIALS per call (0 = LKH's default)
};

// Throws std::runtime_error on an invalid combination (the CLI checks paths itself).
void validate(const Options& opt);

// ---- Evaluation --------------------------------------------------------------

// Number of 1-blocks of the column order `perm` (0-based column ids).
long countBlocks(const ColumnStore& cs, const std::vector<int>& perm);
bool isPermutation(const std::vector<int>& perm, int n);

// ---- Partition into units ------------------------------------------------------

struct Unit {
    int begin, end;  // inclusive positions in the current order
    int size() const { return end - begin + 1; }
};

struct Plan {
    int window;  // columns in the fine window (each is a singleton unit)
    int blocks;  // blocks outside the window (0 when the window covers everything)
};

// Splits the city budget. Guarantees 1 + window + 2 * blocks <= cities, and
// window == n, blocks == 0 whenever n + 1 <= cities (the whole instance fits).
Plan planSizes(int n, int cities, double windowShare);

// Picks `numBlocks - 1` distinct cut positions inside the region [begin, end)
// of `perm`, sorted ascending. A cut at position c separates c - 1 from c, so c
// lies in (begin, end). Weighted: junctions are drawn without replacement with
// probability proportional to the Hamming distance of the pair they separate
// (weak junctions are cut first); Uniform: all junctions are equally likely.
std::vector<int> sampleCuts(const ColumnStore& cs, const std::vector<int>& perm, int begin, int end, int numBlocks, CutRule rule, cbm_rng& rng);

// Units covering [0, n) in order: blocks left of the window, one singleton per
// window column, blocks right of the window. The window starts at windowBegin.
std::vector<Unit> makeUnits(const ColumnStore& cs, const std::vector<int>& perm, int windowBegin, const Plan& plan, CutRule rule, cbm_rng& rng);

// ---- Reduced TSP -------------------------------------------------------------------

// City 0 is the depot. Units follow in order of position: a singleton is one
// city, a block is two consecutive cities (its first and last column).
struct ReducedTsp {
    std::vector<Unit> units;
    std::vector<int> nodeColumn;  // column id of every city (-1 for the depot)
    std::vector<int> nodeUnit;    // unit of every city (-1 for the depot)
    std::vector<int> firstNode, lastNode;  // per unit (equal for a singleton)
    int numNodes() const { return static_cast<int>(nodeColumn.size()); }
};

ReducedTsp buildReducedTsp(const std::vector<int>& perm, const std::vector<Unit>& units);

// Hamming distance between two cities (the depot is the zero column).
int distance(const ColumnStore& cs, const ReducedTsp& tsp, int a, int b);

// TSPLIB problem with explicit weights and one fixed edge per block.
void writeProblem(const ColumnStore& cs, const ReducedTsp& tsp, const std::string& path);
// The current arrangement as a TSPLIB tour (cities in order 1..N).
void writeInitialTour(const ReducedTsp& tsp, const std::string& path);

// Rebuilds the column order from a tour (cities, 0-based, depot = 0, in cycle
// order starting anywhere). Returns false, leaving `out` unspecified, if the tour
// is not a permutation of the cities or breaks the pairing of a block's two ends.
// Either direction of the cycle is accepted: it yields the same order or its reverse.
bool decodeTour(const ReducedTsp& tsp, const std::vector<int>& perm, const std::vector<int>& tour, std::vector<int>& out);

// Number of 1-blocks of the order that `tour` decodes to, computed from the TSP
// alone (cycle length, minus the fixed edges, plus the constant inside blocks),
// without building the order. `perm` is the order the units were cut from.
long predictedBlocks(const ColumnStore& cs, const ReducedTsp& tsp, const std::vector<int>& perm, const std::vector<int>& tour);

// ---- LKH -------------------------------------------------------------------------------

struct LkhOutcome {
    std::vector<int> tour;      // cities, 0-based, in file order; empty if the file was not a valid tour
    bool timeLimitHit = false;  // LKH stopped on TIME_LIMIT
};

// Runs LKH on <workDir>/problem.tsp starting from <workDir>/initial.tour.
// Throws if LKH cannot be run or exits with an error.
LkhOutcome runLkh(const std::string& lkhPath, const std::string& workDir, int numNodes, uint32_t seed, double timeLimit, int maxTrials);

// ---- Search ----------------------------------------------------------------------------------

struct HistoryEntry {
    long iteration;
    long blocks;
    double elapsed;
};

// Where the time goes (seconds, wall clock). The parts do not add up to `Result::elapsed`
// exactly: loop bookkeeping and the clock reads between phases are not attributed.
struct Timing {
    double init = 0;    // starting solution
    double units = 0;   // choosing the window, cutting the blocks, numbering the cities
    double write = 0;   // writing problem.tsp and initial.tour
    double lkh = 0;     // the LKH process (parameter file, run, reading the tour)
    double decode = 0;  // decoding the tour, recounting the blocks, the predicted-cost check
};

// Every iteration ends in exactly one of: improved, equal, worse, invalid, so
// improvements + equalResults + worseResults + invalidTours == iterations.
struct Result {
    std::vector<int> permutation;  // 0-based
    long initialBlocks = 0, bestBlocks = 0;
    std::string stopReason;
    long iterations = 0, improvements = 0;
    long equalResults = 0;    // the new order costs the same as the current one
    long worseResults = 0;    // costs more (never expected: LKH starts from the current arrangement)
    long invalidTours = 0;    // the tour could not be decoded
    long lkhCalls = 0, lkhTimeLimitHits = 0;
    int maxCitiesUsed = 0;
    double meanCities = 0;    // mean TSP size over the iterations
    long iterationToBest = 0;
    double timeToBest = 0;    // seconds from the start of solve() to the best solution
    Plan plan{0, 0};
    Timing timing;
    double elapsed = 0;
    std::vector<HistoryEntry> history;  // initial solution, then every improvement
};

std::vector<int> initialSolution(const ColumnStore& cs, InitMode mode, cbm_rng& rng);

// Runs the search. Needs a writable `workDir`. Throws std::logic_error if the
// cost predicted from the TSP ever disagrees with the recount of the new order.
Result solve(const ColumnStore& cs, const Options& opt, const std::string& workDir);

}  // namespace mrns
