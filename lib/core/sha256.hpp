#pragma once
// SHA-256 (FIPS 180-4) for content keys. Small, dependency-free implementation.
#include <cstdint>
#include <string>

namespace voa::core {

// Lower-case hex digest of the bytes of `data`.
std::string sha256_hex(const std::string& data);

}  // namespace voa::core
