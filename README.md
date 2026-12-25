# Any-Angle Key-Interval A* (AA-KIA*)

C++ implementation of the paper

> **AA-KIA\*: Optimal Any-Angle Pathfinding via Key-Interval Portals and Incremental Funnels**

AA-KIA* finds shortest any-angle paths on grid maps, that is, shortest paths in the continuous free space instead of
paths along grid edges. Free space is decomposed into maximal vertical runs of traversable cells (*intervals*), and only
the intervals at which a path has a choice (*AA-key intervals*) become vertices of the search graph. The index is built
once per map in milliseconds. A search state stores the exact cost of reaching every point of a portal, represented by a
funnel that is updated incrementally. The search is complete and optimal.

## Build

Requires CMake 3.14 or later and a C++17 compiler. There are no other dependencies.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure   # --test-dir needs CMake 3.20 or later
```

## Use as a library

Link the CMake target `aakia`, or add the files in `src/` to your project.

```cpp
#include <vector>

#include "AAKIAStar.h"
#include "AAKeyIntervalGraph.h"

int main() {
    // grid[y][x]: 0 = traversable, anything else = blocked; rows increase downward
    const aakia::Grid grid = {
        {0, 0, 0, 0},
        {0, 1, 1, 0},
        {0, 0, 0, 0},
    };

    const aakia::AAKeyIntervalGraph graph(grid);  // the index, built once per map; the grid is not needed afterwards
    aakia::AAKIAStar solver(graph);

    // the vertices of a shortest path from (x, y) = (0, 3) to (4, 1), here (0, 3), (3, 2), (4, 1); an empty vector if
    // there is none
    const std::vector<aakia::Vertex> path = solver.search({0, 3}, {4, 1});
    return path.size() == 3 && path[1] == aakia::Vertex(3, 2) ? 0 : 1;
}
```

An `AAKIAStar` object reuses its memory between queries and must not be used by several threads at once. Any number of
solvers can share one `AAKeyIntervalGraph`.

**Coordinates.** Cell `(x, y)` covers the square `[x, x+1] x [y, y+1]`. The start and the target are grid vertices, that
is, corners of cells: `(x, y)` is the top-left corner of cell `(x, y)`. A path may touch obstacles and run along them,
but it must not pass between two diagonally adjacent blocked cells. As in the paper, a vertex at which two such cells
meet (a *double corner*) cannot be the start or the target; `AAKeyIntervalGraph::isQueryPoint` tests this, and `search`
returns an empty path for such a query.

## Run on benchmark maps

`aakia_benchmark` reads the map and scenario files of the [MovingAI benchmarks](https://movingai.com/benchmarks/):

```bash
./build/aakia_benchmark examples/figure1.map examples/figure1.map.scen --verify
```

It prints the size of the index, the preprocessing time, the retained memory, and the mean number of expanded states and
query time. Options:

| Option | Effect |
|---|---|
| `--runs N` | number of timed preprocessing runs and timed passes over the queries (default 5); medians are reported |
| `--verify` | check every path on the cells, and its length against a visibility graph (slow on maps with many obstacle corners) |
| `--csv FILE` | write the path length, the number of path vertices and the number of expanded states of every query |

## Relation to the paper

| Paper | Code |
|---|---|
| Intervals, portals, AA-key-interval graph, AA-corridors, the bound λ(e) | `src/AAKeyIntervalGraph.*` |
| Funnel states, Propagate, finishing a funnel | `src/Funnel.*` |
| Dominance: support certificate, endpoint test, exact piecewise profiles | `src/Dominance.*` |
| Search (Algorithm 1), query keys, forced steps, corridor heuristic, turn states, path construction | `src/AAKIAStar.*` |
| Priority queue OPEN | `src/BucketQueue.h` |
| Map and scenario reader, benchmark program, visibility-graph reference | `tools/` |
| Checks of the definitions, the size bounds, and optimality | `test/aakia_test.cpp` |

The search is Algorithm 1 with the implementation remarks of the supplementary material; they are also listed in
`src/AAKIAStar.h`.

This is a cleaned-up version of the implementation used in the experiments. On all 1,738,298 benchmark queries without
an endpoint on a double corner (612 MovingAI maps and 35 Iron Harvest maps), it returns paths of the same length with
the same number of vertices and expands the same number of states. The times in the paper were measured with the
original implementation. The baselines are not part of this repository.

## Citation

The BibTeX entry will be added when the paper is published.

## License

[MIT](LICENSE)
