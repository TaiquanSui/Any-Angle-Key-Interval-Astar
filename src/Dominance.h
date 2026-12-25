#pragma once

#include <cstdint>
#include <vector>

#include "Funnel.h"
#include "Geometry.h"

namespace aakia {

// The profile Phi_n(q) = g + delta_S(q) of a state n = (e, S, g) on its exit portal P_e. S and g must not change once
// the profile has been compared, since results are kept for later comparisons.
struct Profile {
    Funnel funnel;
    double g = 0.0;

private:
    friend class DominanceTest;
    // V_n, the part of P_e that the apex sees through the funnel; empty if visibleLow > visibleHigh
    bool visibleKnown = false;
    double visibleLow = 0.0, visibleHigh = 0.0;
    // Phi_n at the two endpoints of P_e
    bool endpointsKnown[2] = {false, false};
    double atEndpoint[2] = {0.0, 0.0};
    // index of the piecewise form
    static constexpr int NOT_BUILT = -2, UNAVAILABLE = -1;
    int piecewise = NOT_BUILT;
};

/**
 * Certification of dominance between states on the same edge (see the paper, Section "Dominance"): state a dominates
 * state b if Phi_a <= Phi_b everywhere on their exit portal. A dominance that is not certified is not used for pruning,
 * so only the converse, that every certified dominance holds, matters for correctness.
 */
class DominanceTest {
public:
    enum class Result { INCONCLUSIVE, RETAINED_DOMINATES, NEW_DOMINATES };

    // The funnels of all compared profiles must be stored in `funnels`.
    explicit DominanceTest(const FunnelArena& funnels) : funnels_(funnels) {}

    // Forgets all piecewise profiles.
    void clear();

    // Compares a new state with a retained one on exit portal `portal`. The support certificate is evaluated in both
    // directions; the endpoint test and the exact comparison only decide whether the retained state dominates.
    Result compare(Profile& retained, Profile& added, const Segment& portal);

private:
    // Phi(y) = base + |anchor - (x, y)| for low <= y <= high
    struct Piece {
        double low, high;
        double base;
        Point anchor;
    };
    struct Breakpoint {
        double y;
        double value;
    };
    // A profile minus its committed cost g.
    struct PiecewiseProfile {
        std::uint32_t pieceBegin, pieceEnd;            // sorted along the portal
        std::uint32_t breakpointBegin, breakpointEnd;  // in no particular order
    };

    const FunnelArena& funnels_;
    std::vector<Piece> pieces_;
    std::vector<Breakpoint> breakpoints_;
    std::vector<PiecewiseProfile> profiles_;

    bool supportCertificate(Profile& a, const Profile& b, const Segment& portal) const;
    void findVisiblePart(Profile& a, const Segment& portal) const;
    double endpointValue(Profile& a, const Segment& portal, int end) const;
    int piecewise(Profile& a, const Segment& portal);
    bool build(const Funnel& funnel, double base, double x, double low, double high, int depth,
               PiecewiseProfile& profile);
    void addPiece(const PiecewiseProfile& profile, const Piece& piece);
    void addBreakpoint(const PiecewiseProfile& profile, double y, double value);
    double evaluate(const PiecewiseProfile& profile, double x, double y) const;
    bool dominates(const Profile& a, const Profile& b, const Segment& portal) const;
};

}  // namespace aakia
