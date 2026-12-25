#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "Geometry.h"

namespace aakia {

/**
 * One boundary chain of a funnel: a range of vertices in the arena of its side (see FunnelArena), the one next to the
 * apex first. Copying a chain is O(1): the copy refers to the same vertices. A chain is changed in place only if it
 * owns the end of the arena. A copy never does, so its vertices are moved to the end before it is extended, and
 * changing a copy never affects the original. The original must not be changed any more once it has been copied.
 */
struct BoundaryChain {
    std::uint32_t begin = 0;
    std::uint32_t size = 0;
    bool owner = false;

    BoundaryChain() = default;
    BoundaryChain(const BoundaryChain& other) : begin(other.begin), size(other.size) {}
    BoundaryChain(BoundaryChain&& other) noexcept : begin(other.begin), size(other.size), owner(other.owner) {
        other.owner = false;
    }
    BoundaryChain& operator=(const BoundaryChain& other) {
        begin = other.begin;
        size = other.size;
        owner = false;
        return *this;
    }
    BoundaryChain& operator=(BoundaryChain&& other) noexcept {
        begin = other.begin;
        size = other.size;
        owner = other.owner;
        other.owner = false;
        return *this;
    }

    void dropFirst() {
        ++begin;
        --size;
    }
};

// Funnel state S = (r, L, R): the apex r and the boundary chains to the left and to the right of the direction of
// travel. The committed cost g is kept next to it.
struct Funnel {
    Point apex;
    BoundaryChain left, right;
};

// The funnel operations of the paper (Section "States and Funnels") and the storage of all boundary chains of a query.
class FunnelArena {
public:
    void clear() {
        left_.clear();
        right_.clear();
    }

    // (S, g) <- Propagate((S, g), <portals>). If `committed` is given, the vertices to which the apex advances are
    // appended to it.
    void propagate(Funnel& funnel, double& g, const Portal* begin, const Portal* end,
                   std::vector<Point>* committed = nullptr);

    // delta_S(q): the length of the taut path from the apex to q inside the funnel
    double finishLength(const Funnel& funnel, const Point& q) const;

    // Appends the vertices of that path after the apex, including q.
    void finishPath(Funnel funnel, const Point& q, std::vector<Point>& path);

    // The first vertex of a boundary chain, or the apex if the chain is empty.
    const Point& firstLeft(const Funnel& funnel) const {
        return funnel.left.size == 0 ? funnel.apex : left_[funnel.left.begin];
    }
    const Point& firstRight(const Funnel& funnel) const {
        return funnel.right.size == 0 ? funnel.apex : right_[funnel.right.begin];
    }

private:
    std::vector<Point> left_, right_;

    enum class Side { LEFT, RIGHT };
    template <Side side>
    void addEndpoint(Funnel& funnel, double& g, const Point& q, std::vector<Point>* committed);
};

}  // namespace aakia
