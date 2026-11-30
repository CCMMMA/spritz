// Minimal program linking the installed sprtzpp library (MIT, clean-room).
// Usage: sprtzpp_consumer [config.json]
#include <exception>

#include "sprtzpp/config.hpp"
#include "sprtzpp/log.hpp"

int main(int argc, char** argv) {
  sprtzpp::log::configure(false);
  SPRTZ_LOG_INFO("sprtzpp library version %s", SPRTZPP_VERSION);
  if (argc < 2) return 0;
  try {
    const sprtzpp::SuiteConfig cfg = sprtzpp::load_config(argv[1]);
    SPRTZ_LOG_INFO("valid: grid=%lldx%lld sources=%zu receptors=%zu", cfg.grid.nx, cfg.grid.ny, cfg.sources.size(),
                   cfg.receptors.size());
  } catch (const std::exception& exc) {
    SPRTZ_LOG_ERROR("%s", exc.what());
    return 1;
  }
  return 0;
}
