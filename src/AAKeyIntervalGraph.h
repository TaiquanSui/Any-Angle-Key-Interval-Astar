#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "Geometry.h"

namespace aakia {

/**
 * The index of AA-KIA*: all intervals of a grid, the AA-key-interval graph and the connected components of the
 * direct-neighbor graph. It is built once per map and replaces the grid at query time (the intervals encode the map
 * losslessly), so the grid is not retained.
 *
 * Definitions (see the paper, Section "Preliminaries"):
 *   interval          <x, y_s, y_e>, a maximal run of traversable cells in column x; it covers the rectangle
 *                     R(I) = [x, x + 1] x [y_s, y_e + 1]
 *   direct neighbors  intervals of adjacent columns that contain cells of a common row; the segment that their
 *                     rectangles share is their portal
 *   AA-key interval   an interval with more than one direct neighbor on the left or more than one on the right
 *   edge e = (K -> N) for an AA-key interval K and a direct neighbor N, the walk that starts with K and N and keeps
 *                     its horizontal direction until it reaches an AA-key interval; there is no edge if it ends
 *                     before. Its intervals are the interval chain Gamma(e) = (I_0, ..., I_m), I_0 = K, I_1 = N.
 *   AA-corridor       a maximal connected set of non-key intervals: a chain with at most one adjacent AA-key interval
 *                     at each end
 *
 * Numbering: an interval id is the rank of an interval in column-major order (x, then y_s), and a key index is the
 * rank of an AA-key interval in the same order. The direct neighbors of an interval on one side are therefore a
 * contiguous range of ids. A horizontal direction is -1 (left) or +1 (right).
 */
class AAKeyIntervalGraph {
public:
    struct KeyInterval {
        int leftFirst, leftCount;    // direct neighbors on the left:  ids [leftFirst, leftFirst + leftCount)
        int rightFirst, rightCount;  // direct neighbors on the right: ids [rightFirst, rightFirst + rightCount)
        int component;               // connected component of the direct-neighbor graph
    };

    struct Edge {
        int tail;           // key index of K = I_0
        int head;           // key index of I_m
        int exit;           // interval id of N = I_1
        int entry;          // interval id of I_{m-1}, called entry(e) in the paper
        int direction;      // horizontal direction of the chain
        int length;         // m, the number of portals of the chain
        double lowerBound;  // lambda(e): no path through the portals of the chain is shorter
        // The portals of the chain without redundant ones. The first and the last are always kept: the exit portal
        // P_e and the portal between I_{m-1} and I_m.
        std::uint32_t portalBegin, portalEnd;
    };

    struct Corridor {
        int key[2];     // key indices of the adjacent AA-key intervals on the left and on the right, -1 if none
        int component;  // connected component of the direct-neighbor graph
    };

    // Throws std::invalid_argument if the rows of the grid differ in width.
    explicit AAKeyIntervalGraph(const Grid& grid);

    int width() const { return width_; }
    int height() const { return height_; }

    // ---- intervals ----
    int intervalCount() const { return static_cast<int>(start_.size()); }
    // id of the interval containing cell (x, y), or -1 if it is blocked or outside the grid; O(log) in the column's
    // intervals
    int findInterval(int x, int y) const;
    int intervalColumn(int id) const;
    int intervalStart(int id) const { return start_[id]; }
    int intervalEnd(int id) const { return end_[id]; }
    // the only direct neighbor of an interval in a direction, or -1 if it has none or several there
    int uniqueNeighbor(int id, int direction) const { return direction < 0 ? leftNeighbor_[id] : rightNeighbor_[id]; }
    // key index of an interval, or -1 if it is not AA-key
    int keyOf(int id) const { return tag_[id] >= 0 ? tag_[id] : -1; }
    // AA-corridor of an interval, or -1 if it is AA-key
    int corridorOf(int id) const { return tag_[id] < 0 ? ~tag_[id] : -1; }
    int componentOf(int id) const {
        return tag_[id] >= 0 ? keys_[tag_[id]].component : corridors_[~tag_[id]].component;
    }
    const Corridor& corridor(int c) const { return corridors_[c]; }

    // ---- AA-key-interval graph ----
    int keyCount() const { return static_cast<int>(keys_.size()); }
    const KeyInterval& key(int k) const { return keys_[k]; }
    int edgeCount() const { return static_cast<int>(edges_.size()); }
    const Edge& edge(int e) const { return edges_[e]; }
    // the edges leaving key interval k: [firstEdge(k), firstEdge(k + 1))
    int firstEdge(int k) const { return edgeBegin_[k]; }
    const Portal* portalsBegin(const Edge& e) const { return portals_.data() + e.portalBegin; }
    const Portal* portalsEnd(const Edge& e) const { return portals_.data() + e.portalEnd; }

    // ---- query points ----
    // whether two diagonally opposite cells at a grid vertex are traversable and the other two are blocked
    bool isDoubleCorner(const Vertex& v) const;
    // whether v is a vertex of a traversable cell and not a double corner; only such points can be start or target
    bool isQueryPoint(const Vertex& v) const;
    // an interval whose rectangle contains the query point v
    int intervalAt(const Vertex& v) const;
    // whether the segment between two query points is feasible
    bool visible(const Vertex& a, const Vertex& b) const;

    // The portal between two direct neighbors, the second one in the given direction from the first, which lies in
    // column x.
    Portal portalBetween(int from, int to, int x, int direction) const;
    // Removes redundant portals of a horizontally monotone chain: those that contain every point in which a segment
    // between the two neighboring kept portals can cross their column line.
    static void reducePortals(std::vector<Portal>& portals);

    // retained memory in bytes
    std::size_t memoryBytes() const;

private:
    int width_ = 0;
    int height_ = 0;

    std::vector<int> columnBegin_;  // per column: id of its first interval (width + 1 entries)
    std::vector<int> start_, end_;  // per interval
    std::vector<int> tag_;          // per interval: key index if >= 0, otherwise ~(corridor index)
    std::vector<int> leftNeighbor_, rightNeighbor_;

    std::vector<KeyInterval> keys_;
    std::vector<int> edgeBegin_;  // per key interval (keys + 1 entries)
    std::vector<Edge> edges_;
    std::vector<Portal> portals_;
    std::vector<Corridor> corridors_;

    void extractIntervals(const Grid& grid);
    void selectKeyIntervals();
    void traceCorridors();
    void labelComponents();
    void traceEdges();
};

}  // namespace aakia
