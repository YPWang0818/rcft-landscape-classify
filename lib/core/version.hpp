#pragma once
// Build identification shared by every binary of the engine.
#include <string_view>

namespace voa::core {

// `git describe --always --dirty --tags` at build time ("unknown" outside a checkout).
std::string_view version();

// "release" or "debug".
std::string_view build_mode();

}  // namespace voa::core
