// Tests of the index and of AA-KIA*, against definitions evaluated directly on the cells and against a visibility
// graph. No test framework is needed; the exit code is 0 iff all checks pass.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "AAKIAStar.h"
#include "AAKeyIntervalGraph.h"
#include "PathCheck.h"

using aakia::AAKeyIntervalGraph;
using aakia::AAKIAStar;
using aakia::Grid;
using aakia::Portal;
using aakia::Vertex;

namespace {

int failures = 0;

#define CHECK(condition)                                                        \
    do {                                                                        \
        if (!(condition) && ++failures <= 20) {                                 \
            std::printf("%s:%d: failed: %s\n", __FILE__, __LINE__, #condition); \
        }                                                                       \
    } while (false)

Grid parse(const std::vector<std::string>& rows) {
    Grid grid;
    for (const auto& row : rows) {
        grid.emplace_back();
        for (char c : row) grid.back().push_back(c == '.' ? 0 : 1);
    }
    return grid;
}

Grid randomGrid(std::mt19937& rng, int width, int height, double density) {
    std::bernoulli_distribution blocked(density);
    Grid grid(height, std::vector<int>(width, 0));
    for (auto& row : grid)
        for (int& cell : row) cell = blocked(rng) ? 1 : 0;
    return grid;
}

// Figure 1 of the paper, upside down since rows increase downward here.
Grid figure1() {
    return parse({".....######...",
                  "......#####...",
                  ".......###....",
                  "...##..###....",
                  "#####.........",
                  "#####.........",
                  "######........",
                  ".....##.......",
                  "......#######.",
                  ".......######.",
                  ".........##...",
                  "..............",
                  ".............."});
}

// ---- the paper's definitions, evaluated naively ----

struct Interval {
    int x, start, end;
};

bool areDirectNeighbors(const Interval& a, const Interval& b) {
    return std::abs(a.x - b.x) == 1 && a.start <= b.end && b.start <= a.end;
}

std::vector<Interval> intervalsOf(const Grid& grid) {
    std::vector<Interval> intervals;
    const int height = static_cast<int>(grid.size()), width = static_cast<int>(grid[0].size());
    for (int x = 0; x < width; ++x) {
        for (int y = 0; y < height; ++y) {
            if (grid[y][x] != 0 || (y > 0 && grid[y - 1][x] == 0)) continue;
            int end = y;
            while (end + 1 < height && grid[end + 1][x] == 0) ++end;
            intervals.push_back({x, y, end});
        }
    }
    return intervals;
}

void checkIndex(const Grid& grid) {
    const AAKeyIntervalGraph graph(grid);
    const std::vector<Interval> intervals = intervalsOf(grid);
    const int count = static_cast<int>(intervals.size());
    CHECK(graph.intervalCount() == count);
    if (graph.intervalCount() != count) return;

    // neighbors[i][0] and neighbors[i][1]: direct neighbors on the left and on the right
    std::vector<std::vector<int>> neighbors[2];
    neighbors[0].resize(count);
    neighbors[1].resize(count);
    std::vector<int> component(count);
    std::iota(component.begin(), component.end(), 0);
    const auto find = [](std::vector<int>& root, int i) {
        while (root[i] != i) i = root[i];
        return i;
    };
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < count; ++j) {
            if (!areDirectNeighbors(intervals[i], intervals[j])) continue;
            neighbors[intervals[j].x > intervals[i].x][i].push_back(j);
            component[find(component, i)] = find(component, j);
        }
    }

    int keys = 0;
    std::vector<int> root(graph.keyCount());  // weakly connected components of the graph
    std::iota(root.begin(), root.end(), 0);
    for (int i = 0; i < count; ++i) {
        const Interval& interval = intervals[i];
        CHECK(graph.intervalColumn(i) == interval.x);
        CHECK(graph.intervalStart(i) == interval.start && graph.intervalEnd(i) == interval.end);
        for (int side : {0, 1}) {
            const auto& ids = neighbors[side][i];
            CHECK(graph.uniqueNeighbor(i, side == 0 ? -1 : 1) == (ids.size() == 1 ? ids[0] : -1));
        }
        for (int j = 0; j < count; ++j) {
            CHECK((graph.componentOf(i) == graph.componentOf(j)) == (find(component, i) == find(component, j)));
        }
        const bool isKey = neighbors[0][i].size() > 1 || neighbors[1][i].size() > 1;
        CHECK((graph.keyOf(i) >= 0) == isKey);
        CHECK((graph.corridorOf(i) >= 0) == !isKey);
        if (!isKey) continue;
        ++keys;

        // the edges, in the order of the direct neighbors
        int e = graph.firstEdge(graph.keyOf(i));
        for (int side : {0, 1}) {
            for (int neighbor : neighbors[side][i]) {
                std::vector<int> chain{i, neighbor};
                while (graph.keyOf(chain.back()) < 0 && !neighbors[side][chain.back()].empty()) {
                    chain.push_back(neighbors[side][chain.back()][0]);
                }
                if (graph.keyOf(chain.back()) < 0) continue;  // dead end
                CHECK(e < graph.firstEdge(graph.keyOf(i) + 1));
                if (e >= graph.firstEdge(graph.keyOf(i) + 1)) return;
                const auto& edge = graph.edge(e++);
                CHECK(edge.tail == graph.keyOf(i) && edge.head == graph.keyOf(chain.back()));
                CHECK(edge.exit == neighbor && edge.entry == chain[chain.size() - 2]);
                CHECK(edge.direction == (side == 0 ? -1 : 1) && edge.length == static_cast<int>(chain.size()) - 1);
                root[find(root, edge.tail)] = find(root, edge.head);

                // The first and the last portal are kept, and lambda(e) is a lower bound for any choice of points.
                std::vector<Portal> portals;
                for (std::size_t k = 1; k < chain.size(); ++k) {
                    portals.push_back(graph.portalBetween(chain[k - 1], chain[k], intervals[chain[k - 1]].x,
                                                          edge.direction));
                }
                const auto same = [](const Portal& a, const Portal& b) {
                    return a.x == b.x && a.left == b.left && a.right == b.right;
                };
                CHECK(same(*graph.portalsBegin(edge), portals.front()));
                CHECK(same(graph.portalsEnd(edge)[-1], portals.back()));
                for (int choice = 0; choice < 3; ++choice) {
                    double length = 0.0;
                    for (std::size_t k = 1; k < portals.size(); ++k) {
                        const auto pointOn = [&](const Portal& p) {
                            const double y = choice == 0 ? p.left : choice == 1 ? p.right : 0.5 * (p.left + p.right);
                            return aakia::Point{static_cast<double>(p.x), y};
                        };
                        length += aakia::distance(pointOn(portals[k - 1]), pointOn(portals[k]));
                    }
                    CHECK(edge.lowerBound <= length + 1e-9);
                }
            }
        }
        CHECK(e == graph.firstEdge(graph.keyOf(i) + 1));
    }
    CHECK(graph.keyCount() == keys);

    // Proposition "Index Size" of the supplementary material
    int corners = 0, components = 0;
    for (int y = 1; y < graph.height(); ++y)
        for (int x = 1; x < graph.width(); ++x) corners += path_check::blockedAround(grid, Vertex(x, y)) == 1;
    for (int k = 0; k < keys; ++k) components += find(root, k) == k;
    CHECK(2 * keys <= corners);
    CHECK(2 * graph.edgeCount() <= 4 * keys + corners - 4 * components);
}

std::vector<Vertex> queryPointsOf(const Grid& grid) {
    std::vector<Vertex> points;
    for (int y = 0; y <= static_cast<int>(grid.size()); ++y)
        for (int x = 0; x <= static_cast<int>(grid[0].size()); ++x)
            if (path_check::isQueryPoint(grid, Vertex(x, y))) points.emplace_back(x, y);
    return points;
}

void checkQuery(const Grid& grid, const path_check::VisibilityGraph& reference, AAKIAStar& solver, const Vertex& s,
                const Vertex& t) {
    const std::vector<Vertex> path = solver.search(s, t);
    const double optimal = reference.distanceTo(t);
    if (optimal == std::numeric_limits<double>::infinity()) {
        CHECK(path.empty());
    } else {
        CHECK(path_check::isValidPath(grid, path, s, t));
        CHECK(std::abs(aakia::pathLength(path) - optimal) <= 1e-9 * (1.0 + optimal));
    }
}

// AA-KIA* against the visibility graph for all pairs of query points
void checkAllPairs(const Grid& grid) {
    const AAKeyIntervalGraph graph(grid);
    AAKIAStar solver(graph);
    path_check::VisibilityGraph reference(grid);
    const std::vector<Vertex> points = queryPointsOf(grid);
    for (const Vertex& s : points) {
        reference.setStart(s);
        for (const Vertex& t : points) {
            CHECK(graph.visible(s, t) == path_check::isFeasible(grid, s, t));
            checkQuery(grid, reference, solver, s, t);
        }
    }
    for (int y = -1; y <= graph.height() + 1; ++y) {
        for (int x = -1; x <= graph.width() + 1; ++x) {
            const Vertex v(x, y);
            CHECK(graph.isQueryPoint(v) == path_check::isQueryPoint(grid, v));
            CHECK(graph.isDoubleCorner(v) == path_check::isDoubleCorner(grid, v));
        }
    }
}

// ---- tests ----

void testFigure1() {
    const Grid grid = figure1();
    const AAKeyIntervalGraph graph(grid);
    CHECK(graph.intervalCount() == 27);
    CHECK(graph.keyCount() == 1 && graph.keyOf(graph.findInterval(13, 0)) == 0);
    AAKIAStar solver(graph);
    // The turning points are r, u, v and r' of the figure.
    const std::vector<Vertex> expected{{0, 1}, {5, 3}, {13, 8}, {13, 10}, {11, 11}, {1, 13}};
    CHECK(solver.search({0, 1}, {1, 13}) == expected);
    checkIndex(grid);
    checkAllPairs(grid);
}

void testSpecialCases() {
    // no AA-key interval: the edge from I_s leads to I_t
    const Grid corridor = parse({"..####", "#....#", "####.."});
    const AAKeyIntervalGraph corridorGraph(corridor);
    CHECK(corridorGraph.keyCount() == 0);
    AAKIAStar corridorSolver(corridorGraph);
    CHECK((corridorSolver.search({0, 1}, {6, 2}) == std::vector<Vertex>{{0, 1}, {1, 1}, {5, 2}, {6, 2}}));
    checkAllPairs(corridor);

    // endpoints that are equal, on a double corner, in no traversable cell, outside, and unreachable
    const Grid split = parse({"..#..", ".#...", "#..##", "...##"});
    const AAKeyIntervalGraph splitGraph(split);
    AAKIAStar splitSolver(splitGraph);
    CHECK((splitSolver.search({3, 1}, {3, 1}) == std::vector<Vertex>{{3, 1}}));
    CHECK(splitGraph.isDoubleCorner({2, 1}) && splitSolver.search({2, 1}, {4, 1}).empty());
    CHECK(splitSolver.search({4, 1}, {2, 1}).empty());
    CHECK(splitSolver.search({3, 1}, {5, 4}).empty());
    CHECK(splitSolver.search({3, 1}, {7, 1}).empty());
    CHECK(splitSolver.search({0, 0}, {4, 1}).empty());
    checkAllPairs(split);

    // degenerate grids
    CHECK(AAKeyIntervalGraph(Grid{}).intervalCount() == 0);
    CHECK(AAKeyIntervalGraph(Grid(3, std::vector<int>(3, 1))).intervalCount() == 0);
    CHECK(AAKeyIntervalGraph(Grid(5, std::vector<int>(7, 0))).keyCount() == 0);
    bool rejected = false;
    try {
        AAKeyIntervalGraph ragged(Grid{{0, 0, 0}, {0, 0}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    CHECK(rejected);
}

void testAllSmallGrids(int width, int height) {
    const int cells = width * height;
    for (std::uint32_t mask = 0; mask < (1u << cells); ++mask) {
        Grid grid(height, std::vector<int>(width));
        for (int i = 0; i < cells; ++i) grid[i / width][i % width] = (mask >> i) & 1u;
        checkIndex(grid);
        checkAllPairs(grid);
    }
}

void testRandomGrids() {
    std::mt19937 rng(20270101);
    for (int i = 0; i < 300; ++i) {
        const int width = 5 + static_cast<int>(rng() % 10), height = 5 + static_cast<int>(rng() % 10);
        const Grid grid = randomGrid(rng, width, height, 0.05 + 0.4 * (i % 9) / 8.0);
        checkIndex(grid);
        checkAllPairs(grid);
    }
}

// Larger grids, whose searches use all parts of the algorithm, with random queries
void testLargerGrids() {
    std::mt19937 rng(20270102);
    for (int i = 0; i < 40; ++i) {
        const Grid grid = randomGrid(rng, 60, 60, 0.05 + 0.35 * (i % 8) / 7.0);
        const AAKeyIntervalGraph graph(grid);
        AAKIAStar solver(graph);
        path_check::VisibilityGraph reference(grid);
        const std::vector<Vertex> points = queryPointsOf(grid);
        for (int j = 0; j < 20; ++j) {
            const Vertex s = points[rng() % points.size()];
            reference.setStart(s);
            for (int k = 0; k < 50; ++k) checkQuery(grid, reference, solver, s, points[rng() % points.size()]);
        }
    }
}

}  // namespace

int main() {
    const std::pair<const char*, void (*)()> tests[] = {
        {"figure 1", testFigure1},
        {"special cases", testSpecialCases},
        {"all 4 x 3 grids", [] { testAllSmallGrids(4, 3); }},
        {"all 3 x 4 grids", [] { testAllSmallGrids(3, 4); }},
        {"random grids", testRandomGrids},
        {"larger grids", testLargerGrids},
    };
    for (const auto& [name, test] : tests) {
        const int before = failures;
        test();
        std::printf("%-16s %s\n", name, failures == before ? "ok" : "FAILED");
    }
    return failures == 0 ? 0 : 1;
}
