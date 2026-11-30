// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Lagrangian particle screening model (``sprtz.models.particles``).
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "sprtzpp/spritz.hpp"

namespace sprtzpp::particles {

struct RunOptions {
  std::optional<std::string> terrain_input;
  std::optional<long long> n_particles, seed;
  std::string gpu_backend;
};

std::vector<ConcRow> run(const SuiteConfig& config, const std::string& meteo_path, const std::string& output,
                         const std::string& output_format, const RunOptions& options);

}  // namespace sprtzpp::particles
