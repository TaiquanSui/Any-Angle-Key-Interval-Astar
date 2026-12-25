#include "AAKeyIntervalGraph.h"

#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace aakia {

namespace {

int lowEnd(const Portal& portal) { return std::min(portal.left, portal.right); }
int highEnd(const Portal& portal) { return std::max(portal.left, portal.right); }

// lambda(e), see the supplementary material: the chain is cut whenever a portal misses the intersection of the
// y-ranges since the last cut, and each part contributes the straight distance that it forces.
double chainLowerBound(const std::vector<Portal>& portals) {
    double bound = 0.0;
    int segmentStart = portals.front().x;
    int low = lowEnd(portals.front());
    int high = highEnd(portals.front());
    for (const Portal& portal : portals) {
        const int gap = std::max(lowEnd(portal) - high, low - highEnd(portal));
        if (gap > 0) {
            const double dx = portal.x - segmentStart;
            const double dy = gap;
            bound += std::sqrt(dx * dx + dy * dy);
            segmentStart = portal.x;
            low = lowEnd(portal);
            high = highEnd(portal);
        } else {
            low = std::max(low, lowEnd(portal));
            high = std::min(high, highEnd(portal));
        }
    }
    return bound + std::abs(portals.back().x - segmentStart);
}

// Appends the portals strictly between `begin` and `end` that have to be kept if these two are kept.
void keepNecessary(const std::vector<Portal>& portals, std::size_t begin, std::size_t end,
                   std::vector<Portal>& kept) {
    const double x0 = portals[begin].x, x1 = portals[end].x;
    const double low0 = lowEnd(portals[begin]), low1 = lowEnd(portals[end]);
    const double high0 = highEnd(portals[begin]), high1 = highEnd(portals[end]);
    // the portal that cuts deepest into the band between the two
    std::size_t split = begin;
    double maxCut = 0.0;
    for (std::size_t i = begin + 1; i < end; ++i) {
        const double ratio = (portals[i].x - x0) / (x1 - x0);
        const double cutLow = lowEnd(portals[i]) - (low0 + ratio * (low1 - low0));
        const double cutHigh = (high0 + ratio * (high1 - high0)) - highEnd(portals[i]);
        const double cut = std::max(cutLow, cutHigh);
        if (cut > maxCut) {
            maxCut = cut;
            split = i;
        }
    }
    if (maxCut <= EPSILON) return;
    keepNecessary(portals, begin, split, kept);
    kept.push_back(portals[split]);
    keepNecessary(portals, split, end, kept);
}

template <class T>
std::size_t bytes(const std::vector<T>& v) {
    return v.capacity() * sizeof(T);
}

}  // namespace

AAKeyIntervalGraph::AAKeyIntervalGraph(const Grid& grid)
    : width_(grid.empty() ? 0 : static_cast<int>(grid.front().size())), height_(static_cast<int>(grid.size())) {
    for (const auto& row : grid) {
        if (static_cast<int>(row.size()) != width_) {
            throw std::invalid_argument("AAKeyIntervalGraph: rows differ in width");
        }
    }
    extractIntervals(grid);
    selectKeyIntervals();
    traceCorridors();
    labelComponents();
    traceEdges();
}

// Two row-major passes: the first counts the intervals of every column, the second fills them in.
void AAKeyIntervalGraph::extractIntervals(const Grid& grid) {
    columnBegin_.assign(static_cast<std::size_t>(width_) + 1, 0);
    for (int y = 0; y < height_; ++y) {
        for (int x = 0; x < width_; ++x) {
            if (grid[y][x] == 0 && (y == 0 || grid[y - 1][x] != 0)) ++columnBegin_[x + 1];
        }
    }
    std::partial_sum(columnBegin_.begin(), columnBegin_.end(), columnBegin_.begin());

    start_.resize(columnBegin_[width_]);
    end_.resize(columnBegin_[width_]);
    std::vector<int> next(columnBegin_.begin(), columnBegin_.end() - 1);  // per column: id of its open or next interval
    for (int y = 0; y < height_; ++y) {
        for (int x = 0; x < width_; ++x) {
            if (grid[y][x] != 0) continue;
            if (y == 0 || grid[y - 1][x] != 0) start_[next[x]] = y;
            if (y + 1 == height_ || grid[y + 1][x] != 0) end_[next[x]++] = y;
        }
    }
}

// Finds the direct neighbors of all intervals by a simultaneous scan of adjacent columns and records the AA-key
// intervals. Afterwards tag_ is the key index of an AA-key interval and -1 for the others.
void AAKeyIntervalGraph::selectKeyIntervals() {
    const int count = intervalCount();
    tag_.assign(count, -1);
    leftNeighbor_.assign(count, -1);
    rightNeighbor_.assign(count, -1);

    // direct neighbors of interval `id` in the column with ids [next, last); `next` advances with `id`
    const auto neighbors = [&](int id, int& next, int last) {
        while (next < last && end_[next] < start_[id]) ++next;
        int after = next;
        while (after < last && start_[after] <= end_[id]) ++after;
        return std::make_pair(next, after - next);
    };
    for (int x = 0; x < width_; ++x) {
        int left = x > 0 ? columnBegin_[x - 1] : 0;
        int right = columnBegin_[x + 1];
        const int leftLast = columnBegin_[x];
        const int rightLast = x + 1 < width_ ? columnBegin_[x + 2] : right;
        for (int id = columnBegin_[x]; id < columnBegin_[x + 1]; ++id) {
            const auto onLeft = neighbors(id, left, leftLast);
            const auto onRight = neighbors(id, right, rightLast);
            if (onLeft.second == 1) leftNeighbor_[id] = onLeft.first;
            if (onRight.second == 1) rightNeighbor_[id] = onRight.first;
            if (onLeft.second > 1 || onRight.second > 1) {
                tag_[id] = static_cast<int>(keys_.size());
                keys_.push_back({onLeft.first, onLeft.second, onRight.first, onRight.second, -1});
            }
        }
    }
    keys_.shrink_to_fit();
}

// A non-key interval has at most one direct neighbor on each side, so an AA-corridor is a chain, and the first of its
// intervals in id order is its leftmost one.
void AAKeyIntervalGraph::traceCorridors() {
    std::vector<char> traced(start_.size(), 0);
    for (int first = 0; first < intervalCount(); ++first) {
        if (traced[first] || keyOf(first) >= 0) continue;
        const int index = static_cast<int>(corridors_.size());
        Corridor corridor{{-1, -1}, -1};
        if (leftNeighbor_[first] >= 0) corridor.key[0] = keyOf(leftNeighbor_[first]);
        int id = first;
        while (id >= 0 && keyOf(id) < 0) {
            traced[id] = 1;
            tag_[id] = ~index;
            id = rightNeighbor_[id];
        }
        if (id >= 0) corridor.key[1] = keyOf(id);
        corridors_.push_back(corridor);
    }
    corridors_.shrink_to_fit();
}

// Connected components of the direct-neighbor graph, by union-find over AA-key intervals and AA-corridors.
void AAKeyIntervalGraph::labelComponents() {
    const int keys = keyCount();
    std::vector<int> parent(keys + corridors_.size());
    std::iota(parent.begin(), parent.end(), 0);
    const auto find = [&](int i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
    };
    const auto unite = [&](int i, int j) { parent[find(i)] = find(j); };
    for (std::size_t c = 0; c < corridors_.size(); ++c) {
        for (int k : corridors_[c].key) {
            if (k >= 0) unite(keys + static_cast<int>(c), k);
        }
    }
    for (int k = 0; k < keys; ++k) {
        for (int i = 0; i < keys_[k].rightCount; ++i) {
            const int neighbor = keyOf(keys_[k].rightFirst + i);
            if (neighbor >= 0) unite(k, neighbor);
        }
    }
    for (int k = 0; k < keys; ++k) keys_[k].component = find(k);
    for (std::size_t c = 0; c < corridors_.size(); ++c) corridors_[c].component = find(keys + static_cast<int>(c));
}

void AAKeyIntervalGraph::traceEdges() {
    std::vector<Portal> chain;  // portals of the current walk
    const auto trace = [&](int key, int interval, int x, int neighbor, int direction) {
        chain.clear();
        int from = interval, to = neighbor;
        while (true) {
            chain.push_back(portalBetween(from, to, x, direction));
            if (keyOf(to) >= 0) break;
            from = to;
            x += direction;
            to = uniqueNeighbor(from, direction);
            if (to < 0) return;  // dead end
        }
        Edge edge;
        edge.tail = key;
        edge.head = keyOf(to);
        edge.exit = neighbor;
        edge.entry = from;
        edge.direction = direction;
        edge.length = static_cast<int>(chain.size());
        edge.lowerBound = chainLowerBound(chain);
        reducePortals(chain);
        edge.portalBegin = static_cast<std::uint32_t>(portals_.size());
        portals_.insert(portals_.end(), chain.begin(), chain.end());
        edge.portalEnd = static_cast<std::uint32_t>(portals_.size());
        edges_.push_back(edge);
    };

    edgeBegin_.reserve(keys_.size() + 1);
    for (int x = 0; x < width_; ++x) {
        for (int id = columnBegin_[x]; id < columnBegin_[x + 1]; ++id) {
            const int k = keyOf(id);
            if (k < 0) continue;
            edgeBegin_.push_back(edgeCount());
            const KeyInterval& key = keys_[k];
            for (int i = 0; i < key.leftCount; ++i) trace(k, id, x, key.leftFirst + i, -1);
            for (int i = 0; i < key.rightCount; ++i) trace(k, id, x, key.rightFirst + i, +1);
        }
    }
    edgeBegin_.push_back(edgeCount());
    edges_.shrink_to_fit();
    portals_.shrink_to_fit();
}

int AAKeyIntervalGraph::findInterval(int x, int y) const {
    if (x < 0 || x >= width_ || y < 0 || y >= height_) return -1;
    // the last interval of the column that starts at or above row y
    const auto first = start_.begin() + columnBegin_[x];
    const auto it = std::upper_bound(first, start_.begin() + columnBegin_[x + 1], y);
    if (it == first) return -1;
    const int id = static_cast<int>(it - start_.begin()) - 1;
    return y <= end_[id] ? id : -1;
}

int AAKeyIntervalGraph::intervalColumn(int id) const {
    return static_cast<int>(std::upper_bound(columnBegin_.begin(), columnBegin_.end(), id) - columnBegin_.begin()) - 1;
}

bool AAKeyIntervalGraph::isDoubleCorner(const Vertex& v) const {
    const bool upperLeft = findInterval(v.x - 1, v.y - 1) >= 0, upperRight = findInterval(v.x, v.y - 1) >= 0;
    const bool lowerLeft = findInterval(v.x - 1, v.y) >= 0, lowerRight = findInterval(v.x, v.y) >= 0;
    return upperLeft == lowerRight && upperRight == lowerLeft && upperLeft != upperRight;
}

bool AAKeyIntervalGraph::isQueryPoint(const Vertex& v) const { return intervalAt(v) >= 0 && !isDoubleCorner(v); }

int AAKeyIntervalGraph::intervalAt(const Vertex& v) const {
    for (const Vertex& cell : {v, Vertex(v.x - 1, v.y - 1), Vertex(v.x, v.y - 1), Vertex(v.x - 1, v.y)}) {
        const int id = findInterval(cell.x, cell.y);
        if (id >= 0) return id;
    }
    return -1;
}

bool AAKeyIntervalGraph::visible(const Vertex& a, const Vertex& b) const {
    if (a == b) return true;
    const Vertex from = a.x < b.x || (a.x == b.x && a.y < b.y) ? a : b;
    const Vertex to = from == a ? b : a;
    const int dx = to.x - from.x, dy = to.y - from.y;

    // Every unit piece of a horizontal or vertical segment needs a traversable cell on at least one side; the interior
    // of any other segment crosses, in each column, a range of rows that must lie in one interval.
    if (dx == 0) {
        for (int y = from.y; y < to.y; ++y) {
            if (findInterval(from.x - 1, y) < 0 && findInterval(from.x, y) < 0) return false;
        }
    } else if (dy == 0) {
        for (int x = from.x; x < to.x; ++x) {
            if (findInterval(x, from.y - 1) < 0 && findInterval(x, from.y) < 0) return false;
        }
    } else {
        for (int i = 0; i < dx; ++i) {
            // y-range of the segment in this column, times dx (all values are nonnegative)
            const long long enter = static_cast<long long>(from.y) * dx + static_cast<long long>(i) * dy;
            const long long leave = enter + dy;
            const int first = static_cast<int>(std::min(enter, leave) / dx);
            const int last = static_cast<int>((std::max(enter, leave) - 1) / dx);
            const int id = findInterval(from.x + i, first);
            if (id < 0 || end_[id] < last) return false;
        }
    }
    // The segment must not pass between two diagonally adjacent blocked cells.
    const int steps = std::gcd(dx, std::abs(dy));
    for (int i = 1; i < steps; ++i) {
        if (isDoubleCorner(Vertex(from.x + dx / steps * i, from.y + dy / steps * i))) return false;
    }
    return true;
}

Portal AAKeyIntervalGraph::portalBetween(int from, int to, int x, int direction) const {
    const int low = std::max(start_[from], start_[to]);
    const int high = std::min(end_[from], end_[to]) + 1;
    return direction > 0 ? Portal{x + 1, low, high} : Portal{x, high, low};
}

void AAKeyIntervalGraph::reducePortals(std::vector<Portal>& portals) {
    if (portals.size() <= 2) return;
    std::vector<Portal> kept{portals.front()};
    keepNecessary(portals, 0, portals.size() - 1, kept);
    kept.push_back(portals.back());
    portals.swap(kept);
}

std::size_t AAKeyIntervalGraph::memoryBytes() const {
    return sizeof(*this) + bytes(columnBegin_) + bytes(start_) + bytes(end_) + bytes(tag_) + bytes(leftNeighbor_) +
           bytes(rightNeighbor_) + bytes(keys_) + bytes(edgeBegin_) + bytes(edges_) + bytes(portals_) +
           bytes(corridors_);
}

}  // namespace aakia
