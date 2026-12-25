#include "Dominance.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace aakia {

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr int MAX_DEPTH = 2048;  // recursion limit for building piecewise profiles; beyond it, nothing is certified

// y-coordinate at which the ray from a through b meets the column line at x
double rayAt(const Point& a, const Point& b, double x) {
    if (samePoint(a, b)) return a.y;
    const double dx = b.x - a.x;
    if (std::abs(dx) <= EPSILON) {
        if (std::abs(x - a.x) <= EPSILON) return b.y;
        return b.y >= a.y ? INF : -INF;
    }
    return a.y + (x - a.x) / dx * (b.y - a.y);
}

// Whether baseA + |a - q| <= baseB + |b - q| for all q = (x, y) with low <= y <= high. The difference attains its
// maximum at an end, at the y-coordinate of a or b, or at its only stationary point (see the supplementary material).
bool pieceDominates(double baseA, const Point& a, double baseB, const Point& b, double x, double low, double high) {
    const auto holdsAt = [&](double y) {
        if (y < low - EPSILON || y > high + EPSILON) return true;  // outside the range
        const Point q{x, std::clamp(y, low, high)};
        return baseA + distance(a, q) - baseB - distance(b, q) <= EPSILON;
    };
    if (!holdsAt(low) || !holdsAt(high) || !holdsAt(a.y) || !holdsAt(b.y)) return false;
    const double da = std::abs(a.x - x), db = std::abs(b.x - x);
    if (da > EPSILON && db > EPSILON && std::abs(da - db) > EPSILON) {
        const double y = (db * a.y - da * b.y) / (db - da);
        if ((y - a.y) * (y - b.y) >= -EPSILON && !holdsAt(y)) return false;
    }
    return true;
}

}  // namespace

void DominanceTest::clear() {
    pieces_.clear();
    breakpoints_.clear();
    profiles_.clear();
}

DominanceTest::Result DominanceTest::compare(Profile& retained, Profile& added, const Segment& portal) {
    if (supportCertificate(retained, added, portal)) return Result::RETAINED_DOMINATES;
    if (supportCertificate(added, retained, portal)) return Result::NEW_DOMINATES;
    // endpoint test
    for (int end : {0, 1}) {
        if (endpointValue(retained, portal, end) > endpointValue(added, portal, end) + EPSILON) {
            return Result::INCONCLUSIVE;
        }
    }
    // exact comparison
    const bool available = piecewise(retained, portal) >= 0 && piecewise(added, portal) >= 0;
    return available && dominates(retained, added, portal) ? Result::RETAINED_DOMINATES : Result::INCONCLUSIVE;
}

// U_a <= L_b on the portal, where L_b(q) = g_b + |r_b - q| and U_a(q) = g_a + |r_a - q'| + |q' - q| for the point q' of
// V_a nearest to q. Inconclusive if V_a is empty.
bool DominanceTest::supportCertificate(Profile& a, const Profile& b, const Segment& portal) const {
    if (!a.visibleKnown) findVisiblePart(a, portal);
    const double visibleLow = a.visibleLow, visibleHigh = a.visibleHigh;
    if (visibleLow > visibleHigh) return false;

    const Point& ra = a.funnel.apex;
    const Point& rb = b.funnel.apex;
    if (samePoint(ra, rb) && a.g <= b.g + EPSILON && portal.low >= visibleLow - EPSILON &&
        portal.high <= visibleHigh + EPSILON) {
        return true;
    }
    // Beyond an end of V_a, U_a grows at rate 1 and L_b is 1-Lipschitz, so the endpoint of the portal decides.
    const auto holdsAtEndpoint = [&](double y, double nearest) {
        const double upper = a.g + distance(ra, Point{portal.x, nearest}) + std::abs(y - nearest);
        return upper <= b.g + distance(rb, Point{portal.x, y}) + EPSILON;
    };
    if (portal.low < visibleLow - EPSILON && !holdsAtEndpoint(portal.low, visibleLow)) return false;
    if (!pieceDominates(a.g, ra, b.g, rb, portal.x, visibleLow, visibleHigh)) return false;
    if (portal.high > visibleHigh + EPSILON && !holdsAtEndpoint(portal.high, visibleHigh)) return false;
    return true;
}

// V_a lies between the rays from the apex through the first vertices of the two boundary chains.
void DominanceTest::findVisiblePart(Profile& a, const Segment& portal) const {
    a.visibleKnown = true;
    a.visibleLow = portal.low;
    a.visibleHigh = portal.high;
    const Point& apex = a.funnel.apex;
    const Point& left = funnels_.firstLeft(a.funnel);
    const Point& right = funnels_.firstRight(a.funnel);
    if (samePoint(apex, left) && samePoint(apex, right)) return;

    const double leftRay = rayAt(apex, left, portal.x);
    const double rightRay = rayAt(apex, right, portal.x);
    // An infinite value belongs to an apex on the column line of the portal, which sees all of it.
    const double low = std::min(leftRay, rightRay), high = std::max(leftRay, rightRay);
    if (std::isfinite(low)) a.visibleLow = std::clamp(low, portal.low, portal.high);
    if (std::isfinite(high)) a.visibleHigh = std::clamp(high, portal.low, portal.high);
    if (a.visibleHigh <= a.visibleLow + EPSILON) {  // empty
        a.visibleLow = INF;
        a.visibleHigh = -INF;
    }
}

double DominanceTest::endpointValue(Profile& a, const Segment& portal, int end) const {
    if (!a.endpointsKnown[end]) {
        a.endpointsKnown[end] = true;
        a.atEndpoint[end] = a.g + funnels_.finishLength(a.funnel, Point{portal.x, end == 0 ? portal.low : portal.high});
    }
    return a.atEndpoint[end];
}

int DominanceTest::piecewise(Profile& a, const Segment& portal) {
    if (a.piecewise == Profile::NOT_BUILT) {
        PiecewiseProfile profile;
        profile.pieceBegin = static_cast<std::uint32_t>(pieces_.size());
        profile.breakpointBegin = static_cast<std::uint32_t>(breakpoints_.size());
        if (build(a.funnel, 0.0, portal.x, portal.low, portal.high, 0, profile)) {
            profile.pieceEnd = static_cast<std::uint32_t>(pieces_.size());
            profile.breakpointEnd = static_cast<std::uint32_t>(breakpoints_.size());
            a.piecewise = static_cast<int>(profiles_.size());
            profiles_.push_back(profile);
        } else {
            pieces_.resize(profile.pieceBegin);
            breakpoints_.resize(profile.breakpointBegin);
            a.piecewise = Profile::UNAVAILABLE;
        }
    }
    return a.piecewise;
}

// Appends the profile over low <= y <= high of a funnel whose apex costs `base`. The rays through the first vertices of
// the boundary chains cut the range into parts. In the part that the apex sees, the cost is that of the straight
// segment. In a part beyond a ray, the path turns at the first vertex of that chain, and the profile is that of the
// funnel from this vertex along the rest of the chain.
bool DominanceTest::build(const Funnel& funnel, double base, double x, double low, double high, int depth,
                          PiecewiseProfile& profile) {
    if (depth > MAX_DEPTH) return false;
    const Point apex = funnel.apex;
    const Point left = funnels_.firstLeft(funnel);
    const Point right = funnels_.firstRight(funnel);
    if (samePoint(apex, left) && samePoint(apex, right)) {
        addPiece(profile, {low, high, base, apex});
        return true;
    }

    double cuts[4] = {low};
    int count = 1;
    for (const Point& first : {left, right}) {
        if (std::abs(first.x - apex.x) <= EPSILON) continue;
        const double y = apex.y + (first.y - apex.y) * (x - apex.x) / (first.x - apex.x);
        if (y > low + EPSILON && y < high - EPSILON) cuts[count++] = y;
    }
    if (count == 3) {
        if (cuts[1] > cuts[2]) std::swap(cuts[1], cuts[2]);
        if (cuts[2] - cuts[1] <= EPSILON) --count;
    }
    cuts[count++] = high;

    // The chain at whose first vertex a path to q turns, by the case distinction of FunnelArena::finishLength.
    enum class Turn { NONE, LEFT, RIGHT };
    const auto turnTowards = [&](const Point& q) {
        const double leftArea = orientation(apex, left, q);
        const double rightArea = orientation(apex, right, q);
        if (funnel.right.size == 0) return leftArea < -EPSILON ? Turn::LEFT : Turn::NONE;
        if (funnel.left.size == 0) return rightArea > EPSILON ? Turn::RIGHT : Turn::NONE;
        if (rightArea < -EPSILON && leftArea <= EPSILON) return Turn::LEFT;
        if (leftArea > EPSILON && rightArea > EPSILON) return Turn::RIGHT;
        return Turn::NONE;
    };

    for (int i = 1; i < count; ++i) {
        const Turn turn = turnTowards(Point{x, 0.5 * (cuts[i - 1] + cuts[i])});
        if (turn == Turn::NONE) {
            addPiece(profile, {cuts[i - 1], cuts[i], base, apex});
            continue;
        }
        Funnel rest;
        rest.apex = turn == Turn::LEFT ? left : right;
        if (turn == Turn::LEFT) {
            rest.left = funnel.left;
            rest.left.dropFirst();
        } else {
            rest.right = funnel.right;
            rest.right.dropFirst();
        }
        const double cost = samePoint(apex, rest.apex) ? base : base + distance(apex, rest.apex);
        if (!build(rest, cost, x, cuts[i - 1], cuts[i], depth + 1, profile)) return false;
    }
    for (int i = 0; i < count; ++i) {
        addBreakpoint(profile, cuts[i], base + funnels_.finishLength(funnel, Point{x, cuts[i]}));
    }
    return true;
}

void DominanceTest::addPiece(const PiecewiseProfile& profile, const Piece& piece) {
    if (pieces_.size() > profile.pieceBegin) {
        Piece& last = pieces_.back();
        if (samePoint(last.anchor, piece.anchor) && std::abs(last.base - piece.base) <= EPSILON &&
            std::abs(last.high - piece.low) <= EPSILON) {
            last.high = piece.high;
            return;
        }
    }
    pieces_.push_back(piece);
}

void DominanceTest::addBreakpoint(const PiecewiseProfile& profile, double y, double value) {
    for (std::size_t i = profile.breakpointBegin; i < breakpoints_.size(); ++i) {
        if (std::abs(breakpoints_[i].y - y) <= EPSILON) {
            breakpoints_[i].value = value;
            return;
        }
    }
    breakpoints_.push_back({y, value});
}

double DominanceTest::evaluate(const PiecewiseProfile& profile, double x, double y) const {
    for (std::uint32_t i = profile.breakpointBegin; i < profile.breakpointEnd; ++i) {
        if (std::abs(breakpoints_[i].y - y) <= EPSILON) return breakpoints_[i].value;
    }
    std::uint32_t i = profile.pieceBegin;
    while (i + 1 < profile.pieceEnd && y > pieces_[i].high + EPSILON) ++i;
    return pieces_[i].base + distance(pieces_[i].anchor, Point{x, y});
}

// A simultaneous scan of the pieces, then a comparison at every breakpoint.
bool DominanceTest::dominates(const Profile& a, const Profile& b, const Segment& portal) const {
    const PiecewiseProfile& pa = profiles_[a.piecewise];
    const PiecewiseProfile& pb = profiles_[b.piecewise];
    std::uint32_t i = pa.pieceBegin, j = pb.pieceBegin;
    double low = portal.low;
    while (low < portal.high - EPSILON) {
        while (i + 1 < pa.pieceEnd && pieces_[i].high <= low + EPSILON) ++i;
        while (j + 1 < pb.pieceEnd && pieces_[j].high <= low + EPSILON) ++j;
        const double high = std::min({pieces_[i].high, pieces_[j].high, portal.high});
        if (high > low + EPSILON &&
            !pieceDominates(pieces_[i].base + a.g, pieces_[i].anchor, pieces_[j].base + b.g, pieces_[j].anchor,
                            portal.x, low, high)) {
            return false;
        }
        low = std::max(low + EPSILON, high);
    }
    const auto holdsAt = [&](double y) {
        return evaluate(pa, portal.x, y) + a.g <= evaluate(pb, portal.x, y) + b.g + EPSILON;
    };
    if (!holdsAt(portal.low) || !holdsAt(portal.high)) return false;
    for (const PiecewiseProfile* profile : {&pa, &pb}) {
        for (std::uint32_t k = profile->breakpointBegin; k < profile->breakpointEnd; ++k) {
            if (!holdsAt(breakpoints_[k].y)) return false;
        }
    }
    return true;
}

}  // namespace aakia
