#pragma once

#include <string>
#include <vector>

#include "Geometry.h"

// Reader for the map and scenario files of the MovingAI benchmarks (https://movingai.com/benchmarks/).
namespace movingai {

struct Query {
    aakia::Vertex start;
    aakia::Vertex target;
};

// '.', 'G' and 'S' are traversable; '@', 'O', 'T' and 'W' are blocked. Throws std::runtime_error on malformed files.
aakia::Grid loadMap(const std::string& path);

// All queries of a .scen file, in file order. The cell coordinates are read as grid vertices, the top-left corners of
// the cells. The optimal lengths stored in the file are ignored, because they refer to eight-connected grids.
std::vector<Query> loadScenario(const std::string& path);

}  // namespace movingai
