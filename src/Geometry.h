#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

namespace aakia {

// A grid vertex: the top-left corner of cell (x, y), where x is the column and y is the row. Rows increase downward,
// and cell (x, y) covers the square [x, x + 1] x [y, y + 1].
struct Vertex {
    int x = 0;
    int y = 0;

    Vertex() = default;
    constexpr Vertex(int x, int y) : x(x), y(y) {}

    friend constexpr bool operator==(const Vertex& a, const Vertex& b) { return a.x == b.x && a.y == b.y; }
    friend constexpr bool operator!=(const Vertex& a, const Vertex& b) { return !(a == b); }
};

// grid[y][x] == 0: traversable; any other value: blocked. All rows have the same width.
using Grid = std::vector<std::vector<int>>;

// Length of a path given by its vertices; 0 for an empty path.
inline double pathLength(const std::vector<Vertex>& path) {
    double length = 0.0;
    for (std::size_t i = 1; i < path.size(); ++i) {
        const double dx = path[i].x - path[i - 1].x, dy = path[i].y - path[i - 1].y;
        length += std::sqrt(dx * dx + dy * dy);
    }
    return length;
}

struct Point {
    double x = 0.0;
    double y = 0.0;
};

// Tolerance of all geometric predicates and cost comparisons.
constexpr double EPSILON = 1e-9;

inline double distance(const Point& a, const Point& b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    return std::sqrt(dx * dx + dy * dy);
}

inline bool samePoint(const Point& a, const Point& b) {
    return std::abs(a.x - b.x) <= EPSILON && std::abs(a.y - b.y) <= EPSILON;
}

// Twice the signed area of the triangle abc: positive if c lies to the right of the ray from a through b (the y-axis
// points downward), negative if it lies to the left.
inline double orientation(const Point& a, const Point& b, const Point& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// A portal oriented for a direction of travel: the vertical segment at x between y = left and y = right, its endpoints
// to the left and to the right of the direction of travel.
struct Portal {
    int x = 0;
    int left = 0;
    int right = 0;
};

// The same segment without orientation, low <= high.
struct Segment {
    double x = 0.0;
    double low = 0.0;
    double high = 0.0;

    Segment() = default;
    explicit Segment(const Portal& portal)
        : x(portal.x),
          low(portal.left < portal.right ? portal.left : portal.right),
          high(portal.left < portal.right ? portal.right : portal.left) {}
};

}  // namespace aakia
