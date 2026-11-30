// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzWRF: dimension-aware extraction of near-surface and model-level
// meteorology from WRF or WRF-like NetCDF, equivalent to
// ``sprtz.models.spritzwrf.load_near_surface_wind``.
#pragma once

#include <optional>
#include <string>

#include "sprtzpp/json.hpp"
#include "sprtzpp/netcdf_cf.hpp"

namespace sprtzpp::spritzwrf {

struct WRFField {
  Field latitude, longitude, u, v;
  std::string source_path;
  long time_index = 0;
  Json metadata = Json::object();
  std::optional<Field> precipitation_rate, u10m, v10m, temperature_2m_c, relative_humidity_2m;
};

WRFField load_near_surface_wind(const std::string& path, std::optional<long> time_index, std::optional<long> level_index);
long wrf_time_count(const std::string& path);
Json describe_wrf_input(const std::string& path);

}  // namespace sprtzpp::spritzwrf
