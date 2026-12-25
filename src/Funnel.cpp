#include "Funnel.h"

#include <algorithm>

namespace aakia {

namespace {

void pushBack(std::vector<Point>& arena, BoundaryChain& chain, const Point& q) {
    if (!chain.owner || chain.begin + chain.size != arena.size()) {
        const std::size_t begin = arena.size();
        arena.resize(begin + chain.size);
        std::copy_n(arena.begin() + chain.begin, chain.size, arena.begin() + static_cast<std::ptrdiff_t>(begin));
        chain.begin = static_cast<std::uint32_t>(begin);
        chain.owner = true;
    }
    arena.push_back(q);
    ++chain.size;
}

void popBack(std::vector<Point>& arena, BoundaryChain& chain) {
    if (chain.owner && chain.begin + chain.size == arena.size()) arena.pop_back();
    --chain.size;
}

}  // namespace

void FunnelArena::propagate(Funnel& funnel, double& g, const Portal* begin, const Portal* end,
                            std::vector<Point>* committed) {
    for (const Portal* portal = begin; portal != end; ++portal) {
        const double x = portal->x;
        addEndpoint<Side::RIGHT>(funnel, g, Point{x, static_cast<double>(portal->right)}, committed);
        addEndpoint<Side::LEFT>(funnel, g, Point{x, static_cast<double>(portal->left)}, committed);
    }
}

// Tightens the chain of one side by a new endpoint q. The vertices that q hides are removed. If q hides the whole chain
// and lies beyond the first vertex of the opposite chain, the funnel collapses: the apex advances along the opposite
// chain, committing its segments, until it sees q.
template <FunnelArena::Side side>
void FunnelArena::addEndpoint(Funnel& funnel, double& g, const Point& q, std::vector<Point>* committed) {
    constexpr bool right = side == Side::RIGHT;
    std::vector<Point>& arena = right ? right_ : left_;
    const std::vector<Point>& oppositeArena = right ? left_ : right_;
    BoundaryChain& chain = right ? funnel.right : funnel.left;
    BoundaryChain& opposite = right ? funnel.left : funnel.right;
    // orientation, mirrored for the left side: q tightens the chain at the ray from a through b if this is <= 0
    const auto turn = [](const Point& a, const Point& b, const Point& c) {
        return right ? orientation(a, b, c) : -orientation(a, b, c);
    };

    while (chain.size >= 2) {
        const Point* last = arena.data() + chain.begin + chain.size - 1;
        if (turn(last[-1], last[0], q) > EPSILON) break;
        popBack(arena, chain);
    }
    if (chain.size == 1) {
        const double area = turn(funnel.apex, arena[chain.begin], q);
        if (area <= EPSILON) {
            popBack(arena, chain);
            if (area < -EPSILON) {
                while (opposite.size > 0 && turn(funnel.apex, oppositeArena[opposite.begin], q) <= EPSILON) {
                    const Point next = oppositeArena[opposite.begin];
                    if (!samePoint(funnel.apex, next)) {
                        g += distance(funnel.apex, next);
                        if (committed != nullptr) committed->push_back(next);
                    }
                    funnel.apex = next;
                    opposite.dropFirst();
                }
            }
        }
    }
    pushBack(arena, chain, q);
}

// A read-only replay of propagating the funnel through the degenerate portal {q}.
double FunnelArena::finishLength(const Funnel& funnel, const Point& q) const {
    if (funnel.left.size == 0 && funnel.right.size == 0) return distance(funnel.apex, q);

    Point apex = funnel.apex;
    double length = 0.0;
    const auto advance = [&](const Point& next) {
        if (!samePoint(apex, next)) length += distance(apex, next);
        apex = next;
    };
    const Point* left = left_.data() + funnel.left.begin;
    const Point* leftEnd = left + funnel.left.size;
    const Point* right = right_.data() + funnel.right.begin;
    const Point* rightEnd = right + funnel.right.size;

    // q as the right endpoint
    while (rightEnd - right >= 2 && orientation(rightEnd[-2], rightEnd[-1], q) <= EPSILON) --rightEnd;
    if (rightEnd - right == 1) {
        const double area = orientation(apex, *right, q);
        if (area <= EPSILON) {
            --rightEnd;
            if (area < -EPSILON) {
                while (left != leftEnd && orientation(apex, *left, q) <= EPSILON) advance(*left++);
            }
        }
    }
    // q as the left endpoint; the right chain now ends with q
    while (leftEnd - left >= 2 && orientation(leftEnd[-2], leftEnd[-1], q) >= -EPSILON) --leftEnd;
    if (leftEnd - left == 1 && orientation(apex, *left, q) > EPSILON) {
        while (right != rightEnd && orientation(apex, *right, q) >= -EPSILON) advance(*right++);
        if (right == rightEnd) advance(q);
    }
    if (!samePoint(apex, q)) length += distance(apex, q);
    return length;
}

void FunnelArena::finishPath(Funnel funnel, const Point& q, std::vector<Point>& path) {
    double g = 0.0;
    addEndpoint<Side::RIGHT>(funnel, g, q, &path);
    addEndpoint<Side::LEFT>(funnel, g, q, &path);
    if (path.empty() || !samePoint(path.back(), q)) path.push_back(q);
}

}  // namespace aakia
