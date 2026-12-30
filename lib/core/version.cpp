#include "core/version.hpp"

#ifndef VOA_VERSION
#define VOA_VERSION "unknown"
#endif

namespace voa::core {

std::string_view version() { return VOA_VERSION; }

std::string_view build_mode() {
#ifdef NDEBUG
    return "release";
#else
    return "debug";
#endif
}

}  // namespace voa::core
