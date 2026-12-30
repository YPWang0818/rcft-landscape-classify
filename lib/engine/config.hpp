#pragma once
// Module configuration: defaults.yaml baked into the image, then `--config extra.yaml`
// files (deep-merged), then `--set a.b.c=value` overrides. The resolved tree is JSON; its hash is
// stored with every result. Scalars stay exact: integers, true/false, null are typed; everything
// else (decimals like 1e-40, rationals like 33/2) stays a string.
#include <string>
#include <vector>

#include "nlohmann/json.hpp"

namespace voa::engine {

using nlohmann::json;

json yaml_to_json(const std::string& yaml_text);
json load_yaml_file(const std::string& path);
// Deep merge: objects merge recursively, anything else is replaced by `over`.
void deep_merge(json& base, const json& over);
// Applies one "a.b.c=value" override (value: JSON if it starts with [ { or ", else a YAML scalar).
void apply_set(json& cfg, const std::string& assignment);
// sha256 of the compact dump.
std::string config_hash(const json& cfg);

}  // namespace voa::engine
