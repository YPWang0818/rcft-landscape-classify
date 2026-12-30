#include "doctest/doctest.h"
#include "engine/config.hpp"

using namespace voa::engine;

TEST_CASE("config: YAML scalars stay exact and overrides apply") {
    json c = yaml_to_json(R"(
rh:
  precision: 768
  thresholds: 1e-40
  ladder: [[15, 16], [15, 32]]
  c: 33/2
  quoted: "123"
  windows: true
  box: null
)");
    CHECK(c["rh"]["precision"] == 768);
    CHECK(c["rh"]["thresholds"] == "1e-40");  // never a float
    CHECK(c["rh"]["ladder"][1][1] == 32);
    CHECK(c["rh"]["c"] == "33/2");
    CHECK(c["rh"]["quoted"] == "123");
    CHECK(c["rh"]["windows"] == true);
    CHECK(c["rh"]["box"].is_null());
    apply_set(c, "rh.precision=1024");
    apply_set(c, "rh.ladder=[[31,64]]");
    apply_set(c, "new.key=hello");
    CHECK(c["rh"]["precision"] == 1024);
    CHECK(c["rh"]["ladder"].size() == 1);
    CHECK(c["new"]["key"] == "hello");
    json over = yaml_to_json("rh: {precision: 512, extra: 1}");
    deep_merge(c, over);
    CHECK(c["rh"]["precision"] == 512);
    CHECK(c["rh"]["extra"] == 1);
    CHECK(c["rh"]["c"] == "33/2");
    CHECK(config_hash(c).size() == 64);
    CHECK_THROWS(apply_set(c, "novalue"));
}
