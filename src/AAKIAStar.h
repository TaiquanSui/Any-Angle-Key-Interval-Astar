#pragma once

#include <cstdint>
#include <limits>
#include <vector>

#include "AAKeyIntervalGraph.h"
#include "BucketQueue.h"
#include "Dominance.h"
#include "Funnel.h"
#include "Geometry.h"

namespace aakia {

/**
 * Any-Angle Key-Interval A* (AA-KIA*): complete and optimal any-angle search between grid vertices (see the paper,
 * Section "Any-Angle Key-Interval A*").
 *
 * A state n = (e, S, g) consists of an edge e = (K -> N) of the AA-key-interval graph, a funnel state S = (r, L, R) and
 * the cost g of the committed path from s to the apex r. It represents the exact profile Phi_n(q) = g + delta_S(q) of
 * its trace on the exit portal P_e.
 *
 * The search is Algorithm 1 of the paper, with the implementation remarks of the supplementary material:
 *   - If the segment between s and t is feasible, it is returned without a search.
 *   - The intervals of s and t are not added to the index as keys. If I_s or I_t is not AA-key, its edges are built for
 *     the query, and states on them are expanded at once instead of being inserted into OPEN.
 *   - The terms of the heuristic that use the last portal of an edge are only evaluated if its chain has more than
 *     three portals, and a small margin is subtracted from the heuristic.
 *
 * The solver keeps a reusable query workspace, so one object must not be used by several threads at once; any number
 * of solvers can share one AAKeyIntervalGraph.
 */
class AAKIAStar {
public:
    // Counters of the last search; all zero if it was answered without a search.
    struct Stats {
        long long expanded = 0;   // states popped from OPEN and expanded
        long long generated = 0;  // states inserted into OPEN
        long long forced = 0;     // forced steps
    };

    // The graph must outlive the solver.
    explicit AAKIAStar(const AAKeyIntervalGraph& graph);
    AAKIAStar(const AAKIAStar&) = delete;
    AAKIAStar& operator=(const AAKIAStar&) = delete;

    // Returns a shortest any-angle path from s to t as the sequence of its vertices, including s and t. The result is
    // empty if t is unreachable from s, or if s or t is not a query point (see AAKeyIntervalGraph::isQueryPoint).
    std::vector<Vertex> search(const Vertex& s, const Vertex& t);

    const Stats& stats() const { return stats_; }

private:
    using Edge = AAKeyIntervalGraph::Edge;

    static constexpr int NONE = -1;
    static constexpr double INF = std::numeric_limits<double>::infinity();

    // An edge of the query graph that is not in the index: it starts at I_s or ends at I_t.
    struct QueryEdge {
        int key;        // key index of its other end; NONE if it leads from I_s to I_t
        int neighbor;   // the interval of its chain next to that key
        int direction;  // horizontal direction of the chain
        std::uint32_t portalBegin, portalEnd;  // in queryPortals_, without redundant portals
    };

    struct State {
        int edge = NONE;
        int step = NONE;          // index in steps_
        int nextRetained = NONE;  // next retained state on the same edge
        bool removed = false;     // dominated by a later state
        Profile profile;          // S and g
    };

    // A state propagated along its edge e to the entry portal of K' = head(e).
    struct Arrival {
        int key = NONE;     // K'
        int tail = NONE;    // K
        int entry = NONE;   // the interval before K' (N_in); NONE for s in K'
        int direction = 0;  // horizontal direction of the chain; 0 for s in K'
        Segment portal;     // the entry portal
        Funnel funnel;
        double g = 0.0;
        int step = NONE;  // index in steps_
    };

    // Parent links: the last edge of a trace and the trace before it.
    struct Step {
        int parent = NONE;
        int edge = NONE;
        int startEdge = NONE;  // for the first step if I_s is not AA-key: index in startEdges_
    };

    // The best complete path found so far.
    struct Incumbent {
        double cost = INF;      // U
        int step = NONE;        // index in steps_
        int targetEdge = NONE;  // index in targetEdges_ if its trace ends with such an edge
    };

    // Search data of an edge, reset when it is first used by a query.
    struct EdgeData {
        std::uint32_t query = 0;
        int firstRetained = NONE;
        double restartCost[2] = {INF, INF};  // the table T: least cost of a turn state per restart point, which is one
                                             // of the two endpoints of the exit portal
    };

    void initialize(int startInterval, int targetInterval);
    QueryEdge makeQueryEdge(int interval, int direction, int stop, bool reversed);
    Arrival arrive(int edge, int tail, Funnel&& funnel, double g, int step);
    void expand(Arrival arrival);
    bool generate(const Arrival& arrival, int edge, State& successor);
    void insert(State&& n, int parentStep);
    double lowerBound(const State& n) const;
    double costToTarget(const Arrival& arrival, const QueryEdge& edge);
    void offerIncumbent(double cost, int step, int targetEdge);
    EdgeData& edgeData(int edge);
    std::vector<Vertex> constructPath();

    const AAKeyIntervalGraph& graph_;
    Stats stats_;

    // query workspace
    Point s_, t_;
    int targetKey_ = NONE;  // key index of I_t, or NONE
    Incumbent incumbent_;
    BucketQueue open_;
    std::vector<State> states_;
    std::vector<Step> steps_;
    std::vector<EdgeData> edgeData_;
    std::uint32_t query_ = 0;
    std::vector<QueryEdge> startEdges_, targetEdges_;
    std::vector<Portal> queryPortals_;
    FunnelArena funnels_;
    DominanceTest dominance_;
    std::vector<int> chain_, admissible_, dominated_;
    std::vector<Portal> chainPortals_;
};

}  // namespace aakia
