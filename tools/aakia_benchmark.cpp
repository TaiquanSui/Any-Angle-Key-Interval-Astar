// Runs AA-KIA* on a MovingAI map and scenario file.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "AAKIAStar.h"
#include "AAKeyIntervalGraph.h"
#include "MovingAI.h"
#include "PathCheck.h"

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

double median(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    const std::size_t half = values.size() / 2;
    return values.size() % 2 == 1 ? values[half] : 0.5 * (values[half - 1] + values[half]);
}

struct Options {
    std::string map, scenario, csv;
    int runs = 5;
    bool verify = false;
};

const char* const USAGE =
    "usage: aakia_benchmark <map> <scen> [--runs N] [--verify] [--csv FILE]\n"
    "  --runs N    timed preprocessing runs and timed passes over the queries (default 5)\n"
    "  --verify    check every path on the cells and its length against a visibility graph\n"
    "              (slow on maps with many obstacle corners)\n"
    "  --csv FILE  write path length (-1: no path), path vertices and expanded states of every query\n";

Options parse(int argc, char** argv) {
    Options options;
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--verify") options.verify = true;
        else if (arg == "--runs" && i + 1 < argc) options.runs = std::max(1, std::atoi(argv[++i]));
        else if (arg == "--csv" && i + 1 < argc) options.csv = argv[++i];
        else if (arg.rfind("--", 0) == 0) throw std::invalid_argument("unknown or incomplete option: " + arg);
        else files.push_back(arg);
    }
    if (files.size() != 2) throw std::invalid_argument("a map file and a scenario file are required");
    options.map = files[0];
    options.scenario = files[1];
    return options;
}

int run(const Options& options) {
    const aakia::Grid grid = movingai::loadMap(options.map);
    std::vector<movingai::Query> queries = movingai::loadScenario(options.scenario);

    std::vector<double> times;
    for (int i = 0; i < options.runs; ++i) {
        const auto start = Clock::now();
        const aakia::AAKeyIntervalGraph timed(grid);
        times.push_back(secondsSince(start));
    }
    const double preprocessing = median(times);

    const aakia::AAKeyIntervalGraph graph(grid);
    long long cells = 0;
    for (const auto& row : grid) cells += std::count(row.begin(), row.end(), 0);
    std::printf("map              %d x %d, %lld traversable cells\n", graph.width(), graph.height(), cells);
    std::printf("index            %d intervals, %d AA-key intervals, %d edges\n", graph.intervalCount(),
                graph.keyCount(), graph.edgeCount());
    std::printf("preprocessing    %.3f ms\n", 1e3 * preprocessing);
    std::printf("retained memory  %.3f MiB\n", static_cast<double>(graph.memoryBytes()) / (1 << 20));

    const std::size_t all = queries.size();
    queries.erase(std::remove_if(queries.begin(), queries.end(),
                                 [&](const movingai::Query& query) {
                                     return !graph.isQueryPoint(query.start) || !graph.isQueryPoint(query.target);
                                 }),
                  queries.end());
    if (queries.size() < all) {
        std::printf("skipped          %zu queries with an endpoint on a double corner or not in free space\n",
                    all - queries.size());
    }
    if (queries.empty()) {
        std::printf("no queries\n");
        return 0;
    }

    // Untimed pass: counters, checks, and warm-up of the query workspace.
    aakia::AAKIAStar solver(graph);
    std::ofstream csv;
    if (!options.csv.empty()) {
        csv.open(options.csv);
        if (!csv) throw std::runtime_error("cannot write " + options.csv);
        csv.precision(12);
        csv << "start_x,start_y,target_x,target_y,length,vertices,expanded\n";
    }
    std::unique_ptr<path_check::VisibilityGraph> reference;
    if (options.verify) reference = std::make_unique<path_check::VisibilityGraph>(grid);
    long long expanded = 0, solved = 0, wrong = 0;
    for (const auto& [s, t] : queries) {
        const auto path = solver.search(s, t);
        const double length = path.empty() ? -1.0 : aakia::pathLength(path);
        expanded += solver.stats().expanded;
        if (!path.empty()) ++solved;
        if (options.verify) {
            reference->setStart(s);
            const double optimal = reference->distanceTo(t);
            const bool correct = path.empty() ? optimal == std::numeric_limits<double>::infinity()
                                              : std::abs(length - optimal) <= 1e-6 &&
                                                    path_check::isValidPath(grid, path, s, t);
            if (!correct) ++wrong;
        }
        if (csv.is_open()) {
            csv << s.x << ',' << s.y << ',' << t.x << ',' << t.y << ',' << length << ',' << path.size() << ','
                << solver.stats().expanded << '\n';
        }
    }

    times.clear();
    std::size_t outputVertices = 0;  // keeps the searches observable
    for (int i = 0; i < options.runs; ++i) {
        const auto start = Clock::now();
        for (const auto& query : queries) outputVertices += solver.search(query.start, query.target).size();
        times.push_back(secondsSince(start));
    }
    const double count = static_cast<double>(queries.size());
    std::printf("queries          %zu, %lld with a path\n", queries.size(), solved);
    std::printf("expanded         %.2f states per query (mean)\n", static_cast<double>(expanded) / count);
    std::printf("query time       %.3f us (mean, including path construction)\n", 1e6 * median(times) / count);
    if (outputVertices == 0) std::printf("no query has a path\n");
    if (options.verify) {
        if (wrong == 0) std::printf("verification     all answers are valid and optimal\n");
        else std::printf("verification     %lld WRONG ANSWERS\n", wrong);
    }
    return wrong == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    Options options;
    try {
        options = parse(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n%s", e.what(), USAGE);
        return 2;
    }
    try {
        return run(options);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
