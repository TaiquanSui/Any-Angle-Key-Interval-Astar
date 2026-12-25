#include "AAKIAStar.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace aakia {

namespace {

constexpr double HEURISTIC_MARGIN = 1e-7;

// Closest points u in P and v in Q of two portals on the same side of an interval. They lie on one column line, and
// their interiors are disjoint.
std::pair<Point, Point> closestPoints(const Segment& p, const Segment& q) {
    if (p.high <= q.low) return {Point{p.x, p.high}, Point{q.x, q.low}};
    return {Point{p.x, p.low}, Point{q.x, q.high}};
}

double distance(const Point& a, const Segment& portal) {
    return distance(a, Point{portal.x, std::clamp(a.y, portal.low, portal.high)});
}

// b_P: the length of a shortest broken line from r through the portal to t
double brokenLine(const Point& r, const Segment& portal, const Point& t) {
    // The segment from r to t, with t mirrored at the column line if both lie on the same side, meets the line at y.
    const double dr = std::abs(portal.x - r.x), dt = std::abs(portal.x - t.x);
    const double y = dr + dt > EPSILON ? (dt * r.y + dr * t.y) / (dr + dt) : r.y;
    const Point q{portal.x, std::clamp(y, portal.low, portal.high)};
    return distance(r, q) + distance(q, t);
}

}  // namespace

AAKIAStar::AAKIAStar(const AAKeyIntervalGraph& graph)
    : graph_(graph), edgeData_(graph.edgeCount()), dominance_(funnels_) {}

std::vector<Vertex> AAKIAStar::search(const Vertex& s, const Vertex& t) {
    stats_ = Stats{};
    if (!graph_.isQueryPoint(s) || !graph_.isQueryPoint(t)) return {};
    const int startInterval = graph_.intervalAt(s);
    const int targetInterval = graph_.intervalAt(t);
    if (graph_.componentOf(startInterval) != graph_.componentOf(targetInterval)) return {};
    if (s == t) return {s};
    if (graph_.visible(s, t)) return {s, t};  // includes I_s = I_t

    s_ = Point{static_cast<double>(s.x), static_cast<double>(s.y)};
    t_ = Point{static_cast<double>(t.x), static_cast<double>(t.y)};
    initialize(startInterval, targetInterval);
    while (!open_.empty() && open_.top().f < incumbent_.cost - EPSILON) {
        const State& n = states_[open_.top().state];
        open_.pop();
        if (n.removed) continue;
        ++stats_.expanded;
        expand(arrive(n.edge, graph_.edge(n.edge).tail, Funnel(n.profile.funnel), n.profile.g, n.step));
    }
    return constructPath();
}

// Builds the edges at I_s and I_t that are not in the index and expands the start states.
void AAKIAStar::initialize(int startInterval, int targetInterval) {
    if (++query_ == 0) {  // the counter wrapped around
        std::fill(edgeData_.begin(), edgeData_.end(), EdgeData{});
        query_ = 1;
    }
    incumbent_ = Incumbent{};
    open_.clear();
    states_.clear();
    steps_.clear();
    startEdges_.clear();
    targetEdges_.clear();
    queryPortals_.clear();
    funnels_.clear();
    dominance_.clear();

    targetKey_ = graph_.keyOf(targetInterval);
    if (targetKey_ == NONE) {
        for (int side : {0, 1}) {
            if (graph_.corridor(graph_.corridorOf(targetInterval)).key[side] == NONE) continue;
            targetEdges_.push_back(makeQueryEdge(targetInterval, side == 0 ? -1 : 1, NONE, true));
        }
    }

    const int startKey = graph_.keyOf(startInterval);
    if (startKey != NONE) {
        steps_.push_back(Step{});
        Arrival arrival;
        arrival.key = startKey;
        arrival.funnel.apex = s_;
        arrival.step = 0;
        expand(std::move(arrival));
        return;
    }

    // If I_t lies in the AA-corridor of I_s, the edge towards it ends there. It comes first, since it gives an
    // incumbent.
    const int corridor = graph_.corridorOf(startInterval);
    const bool shared = graph_.corridorOf(targetInterval) == corridor;
    const int towardTarget = shared ? (targetInterval > startInterval ? 1 : -1) : 0;
    const int first = towardTarget != 0 ? towardTarget : -1;
    for (int direction : {first, -first}) {
        if (direction != towardTarget && graph_.corridor(corridor).key[direction < 0 ? 0 : 1] == NONE) continue;
        const QueryEdge edge = makeQueryEdge(startInterval, direction, targetInterval, false);
        startEdges_.push_back(edge);
        steps_.push_back(Step{NONE, NONE, static_cast<int>(startEdges_.size()) - 1});

        const Portal* portals = queryPortals_.data();
        Arrival arrival;
        arrival.key = edge.key;
        arrival.entry = edge.neighbor;
        arrival.direction = direction;
        arrival.portal = Segment(portals[edge.portalEnd - 1]);
        arrival.funnel.apex = s_;
        arrival.step = static_cast<int>(steps_.size()) - 1;
        funnels_.propagate(arrival.funnel, arrival.g, portals + edge.portalBegin, portals + edge.portalEnd);
        if (edge.key == NONE) {
            offerIncumbent(arrival.g + funnels_.finishLength(arrival.funnel, t_), arrival.step, NONE);
        } else {
            expand(std::move(arrival));
        }
    }
}

// The edge whose chain starts with a non-key interval and leads in a direction to the next AA-key interval, or to the
// interval `stop` if it comes before. If `reversed`, the edge of the opposite direction.
AAKIAStar::QueryEdge AAKIAStar::makeQueryEdge(int interval, int direction, int stop, bool reversed) {
    chain_.assign(1, interval);
    do {
        chain_.push_back(graph_.uniqueNeighbor(chain_.back(), direction));
    } while (graph_.keyOf(chain_.back()) == NONE && chain_.back() != stop);

    QueryEdge edge;
    edge.key = graph_.keyOf(chain_.back());
    edge.neighbor = chain_[chain_.size() - 2];
    edge.direction = reversed ? -direction : direction;
    int x = graph_.intervalColumn(interval);
    if (reversed) {
        x += direction * (static_cast<int>(chain_.size()) - 1);
        std::reverse(chain_.begin(), chain_.end());
    }
    chainPortals_.clear();
    for (std::size_t i = 1; i < chain_.size(); ++i, x += edge.direction) {
        chainPortals_.push_back(graph_.portalBetween(chain_[i - 1], chain_[i], x, edge.direction));
    }
    AAKeyIntervalGraph::reducePortals(chainPortals_);
    edge.portalBegin = static_cast<std::uint32_t>(queryPortals_.size());
    queryPortals_.insert(queryPortals_.end(), chainPortals_.begin(), chainPortals_.end());
    edge.portalEnd = static_cast<std::uint32_t>(queryPortals_.size());
    return edge;
}

// Propagates a funnel on the exit portal of an edge through the residual portals.
AAKIAStar::Arrival AAKIAStar::arrive(int edge, int tail, Funnel&& funnel, double g, int step) {
    const Edge& e = graph_.edge(edge);
    const Portal* end = graph_.portalsEnd(e);
    Arrival arrival;
    arrival.key = e.head;
    arrival.tail = tail;
    arrival.entry = e.entry;
    arrival.direction = e.direction;
    arrival.portal = Segment(end[-1]);
    arrival.funnel = std::move(funnel);
    arrival.g = g;
    arrival.step = step;
    funnels_.propagate(arrival.funnel, arrival.g, graph_.portalsBegin(e) + 1, end);
    return arrival;
}

// One run of Algorithm 1, from the arrival at the head of the first edge: forced steps are followed until the target is
// reached or the successors are inserted. A run ends because the table T admits a turn at the same restart point only
// at a smaller cost, while costs grow along the run.
void AAKIAStar::expand(Arrival arrival) {
    while (true) {
        if (arrival.key == targetKey_) {
            offerIncumbent(arrival.g + funnels_.finishLength(arrival.funnel, t_), arrival.step, NONE);
            return;
        }
        // The edge from this key to I_t, if I_t is not AA-key and lies in an adjacent AA-corridor. In the query graph,
        // it replaces the index edge through I_t.
        int targetNeighbor = NONE;
        for (std::size_t i = 0; i < targetEdges_.size(); ++i) {
            if (targetEdges_[i].key != arrival.key) continue;
            targetNeighbor = targetEdges_[i].neighbor;
            if (targetNeighbor != arrival.entry) {
                offerIncumbent(costToTarget(arrival, targetEdges_[i]), arrival.step, static_cast<int>(i));
            }
        }

        // the set E' of Algorithm 1
        admissible_.clear();
        for (int e = graph_.firstEdge(arrival.key); e < graph_.firstEdge(arrival.key + 1); ++e) {
            const Edge& edge = graph_.edge(e);
            if (edge.exit != arrival.entry && edge.head != arrival.tail && edge.exit != targetNeighbor) {
                admissible_.push_back(e);
            }
        }
        State successor;
        if (admissible_.size() != 1) {
            for (int e : admissible_) {
                if (generate(arrival, e, successor)) insert(std::move(successor), arrival.step);
            }
            return;
        }
        const int e = admissible_.front();
        if (!generate(arrival, e, successor)) return;
        ++stats_.forced;
        steps_.push_back(Step{arrival.step, e, NONE});
        arrival = arrive(e, arrival.key, std::move(successor.profile.funnel), successor.profile.g,
                         static_cast<int>(steps_.size()) - 1);
    }
}

// The successor on an edge that leaves the key of the arrival. Returns false if it is a turn state that does not
// improve on the table T.
bool AAKIAStar::generate(const Arrival& arrival, int edge, State& successor) {
    const Edge& e = graph_.edge(edge);
    const Portal& exit = *graph_.portalsBegin(e);
    successor.edge = edge;
    successor.profile = Profile{};
    Funnel& funnel = successor.profile.funnel;
    double& g = successor.profile.g;
    if (arrival.direction == 0 || arrival.direction == e.direction) {
        funnel = arrival.funnel;
        g = arrival.g;
        funnels_.propagate(funnel, g, &exit, &exit + 1);
        return true;
    }

    const Segment portal(exit);
    const auto [u, v] = closestPoints(arrival.portal, portal);
    g = arrival.g + funnels_.finishLength(arrival.funnel, u) + distance(u, v);
    double& best = edgeData(edge).restartCost[v.y == portal.low ? 0 : 1];
    if (best <= g + EPSILON) return false;
    best = g;
    funnel.apex = v;
    return true;
}

// Insert of the paper: discards n if f(n) >= U or if a retained state on the same edge is certified to dominate it.
// Otherwise removes the retained states that n is certified to dominate, and adds n to OPEN and to the retained states.
void AAKIAStar::insert(State&& n, int parentStep) {
    const double f = lowerBound(n);
    if (f >= incumbent_.cost - EPSILON) return;

    EdgeData& data = edgeData(n.edge);
    const Segment portal(*graph_.portalsBegin(graph_.edge(n.edge)));
    dominated_.clear();
    for (int i = data.firstRetained; i != NONE; i = states_[i].nextRetained) {
        switch (dominance_.compare(states_[i].profile, n.profile, portal)) {
            case DominanceTest::Result::RETAINED_DOMINATES: return;
            case DominanceTest::Result::NEW_DOMINATES: dominated_.push_back(i); break;
            case DominanceTest::Result::INCONCLUSIVE: break;
        }
    }
    for (int i : dominated_) states_[i].removed = true;

    // unlink the removed states and append n
    int* link = &data.firstRetained;
    while (*link != NONE) {
        State& retained = states_[*link];
        if (retained.removed) *link = retained.nextRetained;
        else link = &retained.nextRetained;
    }
    const int id = static_cast<int>(states_.size());
    *link = id;

    steps_.push_back(Step{parentStep, n.edge, NONE});
    n.step = static_cast<int>(steps_.size()) - 1;
    open_.push({f, n.profile.g, id});
    states_.push_back(std::move(n));
    ++stats_.generated;
}

// f(n) = g + h(n) with the corridor heuristic h
double AAKIAStar::lowerBound(const State& n) const {
    const Edge& e = graph_.edge(n.edge);
    const Point& r = n.profile.funnel.apex;
    const double g = n.profile.g;
    const Segment exit(*graph_.portalsBegin(e));
    double direct = brokenLine(r, exit, t_);
    double corridor = g + distance(r, exit) + e.lowerBound;
    if (e.length > 3) {
        const Segment last(graph_.portalsEnd(e)[-1]);
        direct = std::max(direct, brokenLine(r, last, t_));
        corridor += distance(t_, last);
    }
    return std::max(g, std::max(g + direct, corridor) - HEURISTIC_MARGIN);
}

// The cost of the path that continues from an arrival along the edge to I_t.
double AAKIAStar::costToTarget(const Arrival& arrival, const QueryEdge& edge) {
    const Portal* begin = queryPortals_.data() + edge.portalBegin;
    const Portal* end = queryPortals_.data() + edge.portalEnd;
    Funnel funnel;
    double g = arrival.g;
    if (arrival.direction == 0 || arrival.direction == edge.direction) {
        funnel = arrival.funnel;
    } else {
        const auto [u, v] = closestPoints(arrival.portal, Segment(*begin));
        g = arrival.g + funnels_.finishLength(arrival.funnel, u) + distance(u, v);
        funnel.apex = v;
        ++begin;
    }
    funnels_.propagate(funnel, g, begin, end);
    return g + funnels_.finishLength(funnel, t_);
}

void AAKIAStar::offerIncumbent(double cost, int step, int targetEdge) {
    if (cost < incumbent_.cost - EPSILON) incumbent_ = Incumbent{cost, step, targetEdge};
}

AAKIAStar::EdgeData& AAKIAStar::edgeData(int edge) {
    EdgeData& data = edgeData_[edge];
    if (data.query != query_) {
        data = EdgeData{};
        data.query = query_;
    }
    return data;
}

// Replays the portals and turns of the trace of the incumbent.
std::vector<Vertex> AAKIAStar::constructPath() {
    if (incumbent_.cost == INF) return {};
    chain_.clear();
    for (int i = incumbent_.step; i != NONE; i = steps_[i].parent) chain_.push_back(i);

    funnels_.clear();
    std::vector<Point> points{s_};
    Funnel funnel;
    funnel.apex = s_;
    double g = 0.0;
    int direction = 0;  // of the previous edge
    Segment entry;      // its last portal
    const auto follow = [&](const Portal* begin, const Portal* end, int edgeDirection) {
        if (direction != 0 && direction != edgeDirection) {
            const auto [u, v] = closestPoints(entry, Segment(*begin));
            funnels_.finishPath(std::move(funnel), u, points);
            points.push_back(v);
            funnel = Funnel{};
            funnel.apex = v;
            ++begin;
        }
        funnels_.propagate(funnel, g, begin, end, &points);
        direction = edgeDirection;
        entry = Segment(end[-1]);
    };
    const auto followQueryEdge = [&](const QueryEdge& edge) {
        follow(queryPortals_.data() + edge.portalBegin, queryPortals_.data() + edge.portalEnd, edge.direction);
    };
    for (auto i = chain_.rbegin(); i != chain_.rend(); ++i) {
        const Step& step = steps_[*i];
        if (step.edge != NONE) {
            const Edge& edge = graph_.edge(step.edge);
            follow(graph_.portalsBegin(edge), graph_.portalsEnd(edge), edge.direction);
        } else if (step.startEdge != NONE) {
            followQueryEdge(startEdges_[step.startEdge]);
        }
    }
    if (incumbent_.targetEdge != NONE) followQueryEdge(targetEdges_[incumbent_.targetEdge]);
    funnels_.finishPath(std::move(funnel), t_, points);

    // All points are grid vertices. Remove repeated points and those inside a segment.
    std::vector<Vertex> path;
    for (const Point& point : points) {
        const Vertex v(static_cast<int>(std::lround(point.x)), static_cast<int>(std::lround(point.y)));
        if (!path.empty() && path.back() == v) continue;
        while (path.size() >= 2) {
            const Vertex& a = path[path.size() - 2];
            const Vertex& b = path.back();
            if ((b.x - a.x) * (v.y - a.y) != (b.y - a.y) * (v.x - a.x)) break;
            path.pop_back();
        }
        path.push_back(v);
    }
    return path;
}

}  // namespace aakia
