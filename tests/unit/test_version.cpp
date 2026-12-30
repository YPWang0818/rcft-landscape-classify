#include "doctest/doctest.h"

#include "core/version.hpp"

TEST_CASE("version string is set and mode matches the build") {
    CHECK_FALSE(voa::core::version().empty());
#ifdef NDEBUG
    CHECK(voa::core::build_mode() == "release");
#else
    CHECK(voa::core::build_mode() == "debug");
#endif
}
