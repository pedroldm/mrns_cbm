// MRNS command line.
//
// Usage:
//   mrns --filePath=<instance> --lkhPath=<LKH> [--seed=<n>] [--timeLimit=<s>]
//        [--iterations=<n>] [--noImprovement=<n>] [--cities=<n>] [--windowShare=<x>]
//        [--cutRule=weighted|uniform] [--init=greedy|identity] [--acceptEqual=0|1]
//        [--maxTrials=<n>] [--outputPath=<json>] [--workDir=<dir>]
//
// The JSON report uses the same names as the other solvers (best_blocks, a
// 1-based permutation, ...). LKH's MOVE_TYPE / PATCHING_* are the project-wide
// ones (../lkh_common/lkh_params.h).

#include <sys/resource.h>
#include <unistd.h>

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include "../third_party/json/json.hpp"
#include "../lkh_common/lkh_params.h"
#include "mrns.hpp"

using json = nlohmann::json;
namespace fs = std::filesystem;

namespace {

mrns::Options parseArgs(int argc, char* argv[]) {
    mrns::Options opt;
    for (int i = 1; i < argc; i++) {
        const std::string arg = argv[i];
        auto take = [&](const std::string& key, auto setter) {
            if (arg.rfind(key, 0) != 0) return false;
            try {
                setter(arg.substr(key.size()));
            } catch (const std::exception&) {
                throw std::runtime_error("invalid value in " + arg);
            }
            return true;
        };
        const bool known =
            take("--filePath=", [&](const std::string& v) { opt.filePath = v; }) || take("--outputPath=", [&](const std::string& v) { opt.outputPath = v; }) ||
            take("--lkhPath=", [&](const std::string& v) { opt.lkhPath = v; }) || take("--workDir=", [&](const std::string& v) { opt.workDir = v; }) ||
            take("--seed=", [&](const std::string& v) { opt.seed = std::stoul(v); }) ||
            take("--timeLimit=", [&](const std::string& v) { opt.timeLimit = std::stod(v); }) ||
            take("--iterations=", [&](const std::string& v) { opt.iterations = std::stol(v); }) ||
            take("--noImprovement=", [&](const std::string& v) { opt.noImprovement = std::stol(v); }) ||
            take("--cities=", [&](const std::string& v) { opt.cities = std::stoi(v); }) ||
            take("--windowShare=", [&](const std::string& v) { opt.windowShare = std::stod(v); }) ||
            take("--maxTrials=", [&](const std::string& v) { opt.maxTrials = std::stoi(v); }) ||
            take("--acceptEqual=", [&](const std::string& v) {
                if (v != "0" && v != "1") throw std::runtime_error("");
                opt.acceptEqual = v == "1";
            }) ||
            take("--cutRule=", [&](const std::string& v) {
                if (v == "weighted") opt.cutRule = mrns::CutRule::Weighted;
                else if (v == "uniform") opt.cutRule = mrns::CutRule::Uniform;
                else throw std::runtime_error("");
            }) ||
            take("--init=", [&](const std::string& v) {
                if (v == "greedy") opt.init = mrns::InitMode::Greedy;
                else if (v == "identity") opt.init = mrns::InitMode::Identity;
                else throw std::runtime_error("");
            });
        if (!known) throw std::runtime_error("unknown option " + arg);
    }
    if (opt.filePath.empty()) throw std::runtime_error("missing --filePath=<instance>");
    if (opt.lkhPath.empty()) {
        if (const char* env = getenv("LKH_PATH")) opt.lkhPath = env;
    }
    if (opt.lkhPath.empty() || access(opt.lkhPath.c_str(), X_OK) != 0) throw std::runtime_error("LKH not executable: pass --lkhPath=<binary> (or set LKH_PATH)");
    mrns::validate(opt);
    return opt;
}

void writeAtomically(const std::string& path, const std::string& content) {
    const std::string tmp = path + ".tmp";
    {
        std::ofstream out(tmp);
        out << content;
        out.flush();
        if (!out) throw std::runtime_error("cannot write " + tmp);
    }
    fs::rename(tmp, path);
}

}  // namespace

namespace {

// Peak resident memory in kB: of this process, and of the largest child process (LKH). On Linux a
// child's peak is never below its parent's resident size when it was spawned, so for a small LKH
// run `children_peak` just repeats the parent's size.
long peakMemoryKb(int who) {
    rusage usage{};
    return getrusage(who, &usage) == 0 ? usage.ru_maxrss : -1;
}

}  // namespace

int main(int argc, char* argv[]) {
    const auto processStart = std::chrono::steady_clock::now();
    std::string ownedWorkDir;
    int status = 0;
    try {
        mrns::Options opt = parseArgs(argc, argv);
        if (opt.workDir.empty()) {
            std::string pattern = (fs::temp_directory_path() / "mrns-XXXXXX").string();
            if (!mkdtemp(pattern.data())) throw std::runtime_error("cannot create a work directory");
            opt.workDir = ownedWorkDir = pattern;
        } else {
            fs::create_directories(opt.workDir);
        }

        const ColumnStore cs(opt.filePath);
        const double loadSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - processStart).count();
        const mrns::Result res = mrns::solve(cs, opt, opt.workDir);
        if (!mrns::isPermutation(res.permutation, cs.cols()) || mrns::countBlocks(cs, res.permutation) != res.bestBlocks)
            throw std::logic_error("the final solution failed validation");

        json history = json::array();
        for (const auto& h : res.history) history.push_back({{"iteration", h.iteration}, {"blocks", h.blocks}, {"elapsed_s", h.elapsed}});
        std::vector<int> permutation(res.permutation.size());
        for (size_t k = 0; k < permutation.size(); k++) permutation[k] = res.permutation[k] + 1;

        const json out = {
            {"method", "MRNS"},
            {"instance", opt.filePath},
            {"rows", cs.rows()},
            {"cols", cs.cols()},
            {"seed", opt.seed},
            {"parameters",
             {{"time_limit_s", opt.timeLimit},
              {"iterations", opt.iterations},
              {"no_improvement", opt.noImprovement},
              {"cities", opt.cities},
              {"window_share", opt.windowShare},
              {"cut_rule", opt.cutRule == mrns::CutRule::Weighted ? "weighted" : "uniform"},
              {"init", opt.init == mrns::InitMode::Greedy ? "greedy" : "identity"},
              {"accept_equal", opt.acceptEqual},
              {"max_trials", opt.maxTrials},
              {"move_type", CBM_LKH_MOVE_TYPE},
              {"patching_c", CBM_LKH_PATCHING_C},
              {"patching_a", CBM_LKH_PATCHING_A}}},
            {"plan", {{"window_columns", res.plan.window}, {"blocks", res.plan.blocks}}},
            {"initial_blocks", res.initialBlocks},
            {"best_blocks", res.bestBlocks},
            {"validated", true},
            {"stop_reason", res.stopReason},
            {"iterations_completed", res.iterations},
            {"improvements", res.improvements},
            {"elapsed_s", res.elapsed},  // solve() only: the starting solution and the search, not the loading of the instance
            {"load_s", loadSeconds},
            {"total_s", std::chrono::duration<double>(std::chrono::steady_clock::now() - processStart).count()},
            {"time_to_best_s", res.timeToBest},
            {"iteration_to_best", res.iterationToBest},
            {"timing_s", {{"init", res.timing.init}, {"units", res.timing.units}, {"write", res.timing.write}, {"lkh", res.timing.lkh}, {"decode", res.timing.decode}}},
            {"outcomes", {{"improved", res.improvements}, {"equal", res.equalResults}, {"worse", res.worseResults}, {"invalid", res.invalidTours}}},
            {"memory_kb", {{"process_peak", peakMemoryKb(RUSAGE_SELF)}, {"children_peak", peakMemoryKb(RUSAGE_CHILDREN)}}},
            {"lkh", {{"calls", res.lkhCalls}, {"time_s", res.timing.lkh}, {"time_limit_hits", res.lkhTimeLimitHits}, {"invalid_tours", res.invalidTours},
                     {"worse_results", res.worseResults}, {"max_cities_used", res.maxCitiesUsed}, {"mean_cities", res.meanCities}}},
            {"history", history},
            {"permutation", permutation},
        };
        if (opt.outputPath.empty())
            std::cout << out.dump(2) << std::endl;
        else
            writeAtomically(opt.outputPath, out.dump(2) + "\n");
    } catch (const std::exception& e) {
        std::cerr << "mrns error: " << e.what() << std::endl;
        status = 1;
    }
    if (!ownedWorkDir.empty() && status == 0) fs::remove_all(ownedWorkDir);
    return status;
}
