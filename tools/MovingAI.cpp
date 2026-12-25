#include "MovingAI.h"

#include <fstream>
#include <sstream>
#include <stdexcept>

namespace movingai {

aakia::Grid loadMap(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open map file: " + path);

    int width = 0, height = 0;
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream header(line);
        std::string key;
        header >> key;
        if (key == "width") header >> width;
        else if (key == "height") header >> height;
        else if (key == "map") break;
    }
    if (width <= 0 || height <= 0) throw std::runtime_error("invalid map size: " + path);

    aakia::Grid grid(height, std::vector<int>(width, 0));
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            char cell = 0;
            if (!(file >> cell)) throw std::runtime_error("map file ends early: " + path);
            switch (cell) {
                case '.': case 'G': case 'S':
                    grid[y][x] = 0;
                    break;
                case '@': case 'O': case 'T': case 'W':
                    grid[y][x] = 1;
                    break;
                default:
                    throw std::runtime_error(std::string("unknown map character '") + cell + "': " + path);
            }
        }
    }
    return grid;
}

std::vector<Query> loadScenario(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open scenario file: " + path);

    std::vector<Query> queries;
    std::string line;
    std::getline(file, line);  // version
    while (std::getline(file, line)) {
        // bucket, map, map width, map height, start x, start y, goal x, goal y, optimal length
        std::istringstream fields(line);
        std::string bucket, map;
        int width, height;
        Query query;
        if (!(fields >> bucket >> map >> width >> height >> query.start.x >> query.start.y >> query.target.x >>
              query.target.y)) {
            continue;
        }
        queries.push_back(query);
    }
    return queries;
}

}  // namespace movingai
