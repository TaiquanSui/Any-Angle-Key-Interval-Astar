#pragma once

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

#include "Geometry.h"

// Independent reference for tests and for `aakia_benchmark --verify`: feasibility of segments evaluated directly on the
// cells, and optimal lengths from a visibility graph of the obstacle corners.
namespace path_check {

using aakia::Grid;
using aakia::Vertex;

// Cells outside the grid are blocked.
inline bool isFree(const Grid& grid, int x, int y) {
    return y >= 0 && y < static_cast<int>(grid.size()) && x >= 0 && x < static_cast<int>(grid[y].size()) &&
           grid[y][x] == 0;
}

// Number of blocked cells among the four cells at a grid vertex.
inline int blockedAround(const Grid& grid, const Vertex& v) {
    return !isFree(grid, v.x - 1, v.y - 1) + !isFree(grid, v.x, v.y - 1) + !isFree(grid, v.x - 1, v.y) +
           !isFree(grid, v.x, v.y);
}

inline bool isDoubleCorner(const Grid& grid, const Vertex& v) {
    return blockedAround(grid, v) == 2 && isFree(grid, v.x, v.y) == isFree(grid, v.x - 1, v.y - 1);
}

inline bool isQueryPoint(const Grid& grid, const Vertex& v) {
    return blockedAround(grid, v) < 4 && !isDoubleCorner(grid, v);
}

// Whether the segment ab crosses no blocked cell, does not run between two blocked cells, and does not pass between two
// diagonally adjacent blocked cells.
inline bool isFeasible(const Grid& grid, Vertex a, Vertex b) {
    if (b.x < a.x) std::swap(a, b);
    const int dx = b.x - a.x, dy = b.y - a.y;
    for (int x = a.x; x < b.x; ++x) {
        if (dy == 0) {
            if (!isFree(grid, x, a.y - 1) && !isFree(grid, x, a.y)) return false;
            continue;
        }
        // rows that meet the open segment in this column: those with y * dx < high and (y + 1) * dx > low
        const long long y0 = 1LL * a.y * dx + 1LL * (x - a.x) * dy, y1 = y0 + dy;
        const long long low = std::min(y0, y1), high = std::max(y0, y1);
        for (long long y = low / dx; y * dx < high; ++y) {
            if (!isFree(grid, x, static_cast<int>(y))) return false;
        }
    }
    if (dx == 0) {
        for (int y = std::min(a.y, b.y); y < std::max(a.y, b.y); ++y) {
            if (!isFree(grid, a.x - 1, y) && !isFree(grid, a.x, y)) return false;
        }
    }
    const int steps = std::gcd(dx, dy);
    for (int i = 1; i < steps; ++i) {
        if (isDoubleCorner(grid, Vertex(a.x + dx / steps * i, a.y + dy / steps * i))) return false;
    }
    return true;
}

// True if `path` leads from s to t along feasible segments and turns at every vertex in between.
inline bool isValidPath(const Grid& grid, const std::vector<Vertex>& path, const Vertex& s, const Vertex& t) {
    if (path.empty() || path.front() != s || path.back() != t) return false;
    for (std::size_t i = 1; i < path.size(); ++i) {
        if (path[i] == path[i - 1] || !isFeasible(grid, path[i - 1], path[i])) return false;
        if (i < 2) continue;
        const Vertex &a = path[i - 2], &b = path[i - 1], &c = path[i];
        if (isDoubleCorner(grid, b) || (b.x - a.x) * (c.y - b.y) == (b.y - a.y) * (c.x - b.x)) return false;
    }
    return true;
}

// The visibility graph of the grid vertices incident to exactly one blocked cell; shortest paths turn only there. Its
// construction takes time quadratic in their number.
class VisibilityGraph {
public:
    explicit VisibilityGraph(const Grid& grid) : grid_(grid) {
        for (int y = 1; y < static_cast<int>(grid.size()); ++y) {
            for (int x = 1; x < static_cast<int>(grid[0].size()); ++x) {
                if (blockedAround(grid, Vertex(x, y)) == 1) corners_.emplace_back(x, y);
            }
        }
        neighbors_.resize(corners_.size());
        for (std::size_t i = 0; i < corners_.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                if (!isFeasible(grid, corners_[i], corners_[j])) continue;
                const double length = aakia::pathLength({corners_[i], corners_[j]});
                neighbors_[i].emplace_back(j, length);
                neighbors_[j].emplace_back(i, length);
            }
        }
    }

    // Computes the distances from s to all corners.
    void setStart(const Vertex& s) {
        using Entry = std::pair<double, std::size_t>;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> open;
        s_ = s;
        distance_.assign(corners_.size(), std::numeric_limits<double>::infinity());
        for (std::size_t i = 0; i < corners_.size(); ++i) {
            if (!isFeasible(grid_, s, corners_[i])) continue;
            distance_[i] = aakia::pathLength({s, corners_[i]});
            open.emplace(distance_[i], i);
        }
        while (!open.empty()) {
            const auto [d, i] = open.top();
            open.pop();
            if (d > distance_[i]) continue;
            for (const auto& [j, length] : neighbors_[i]) {
                if (d + length >= distance_[j]) continue;
                distance_[j] = d + length;
                open.emplace(distance_[j], j);
            }
        }
    }

    // Shortest-path length from the start to t, infinity if t is unreachable. Both must be query points.
    double distanceTo(const Vertex& t) const {
        if (isFeasible(grid_, s_, t)) return aakia::pathLength({s_, t});
        double best = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < corners_.size(); ++i) {
            const double d = distance_[i] + aakia::pathLength({corners_[i], t});
            if (d < best && isFeasible(grid_, corners_[i], t)) best = d;
        }
        return best;
    }

private:
    const Grid& grid_;
    std::vector<Vertex> corners_;
    std::vector<std::vector<std::pair<std::size_t, double>>> neighbors_;
    Vertex s_;
    std::vector<double> distance_;
};

}  // namespace path_check
