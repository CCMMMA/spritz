// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzPost receptor statistics (``sprtz.models.spritzpost``).
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "sprtzpp/json.hpp"
#include "sprtzpp/netcdf_cf.hpp"

namespace sprtzpp::spritzpost {

std::vector<ConcRow> read_concentrations(const std::string& path);
Json summary(const std::vector<double>& values, long rank, std::optional<long> average_window, const std::string& average_kind);
Json postprocess(const std::vector<ConcRow>& rows, std::optional<double> threshold, long rank, std::optional<long> average_window,
                 const std::string& average_kind);
Json run(const std::string& input, const std::string& output, std::optional<double> threshold, long rank = 1,
         std::optional<long> average_window = std::nullopt, const std::string& average_kind = "running");

}  // namespace sprtzpp::spritzpost
