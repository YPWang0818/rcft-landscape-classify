# Pinned third-party dependencies built by the superbuild in deps/.
# Change a pin on purpose only: update the commit and the SHA256 together.

# HiGHS v1.16.0 (LP solver, linked statically into every program)
set(RLC_HIGHS_VERSION 1.16.0)
set(RLC_HIGHS_COMMIT  f3f113d230429a8c0014b12ab0dd1a3847e58c55)
set(RLC_HIGHS_URL     https://github.com/ERGO-Code/HiGHS/archive/${RLC_HIGHS_COMMIT}.tar.gz)
set(RLC_HIGHS_SHA256  f0448e8fc63db5f3fcba54af42309e8985535fb73f56428444a45f6c8462d4c6)

# RapidJSON (headers only; no release after 1.1.0, which does not compile with recent GCC)
set(RLC_RAPIDJSON_COMMIT 24b5e7a8b27f42fa16b96fc70aade9106cf7102f)
set(RLC_RAPIDJSON_URL    https://github.com/Tencent/rapidjson/archive/${RLC_RAPIDJSON_COMMIT}.tar.gz)
set(RLC_RAPIDJSON_SHA256 2d2601a82d2d3b7e143a3c8d43ef616671391034bc46891a9816b79cf2d3e7a8)

# Elemental, the bootstrap collaboration's fork (SDPB's dense linear algebra). Fetched with git:
# GitLab's generated archives are not guaranteed to be byte-stable, a commit hash is.
set(RLC_ELEMENTAL_REPOSITORY https://gitlab.com/bootstrapcollaboration/elemental.git)
set(RLC_ELEMENTAL_COMMIT     4e03e7a66c0ba08d04edbcfdd951ed72b37655f2)

# SDPB: the git submodule third_party/sdpb (github.com/YPWang0818/sdpb) must be at this commit.
set(RLC_SDPB_COMMIT fc8310acd924c303893489f094d92628d9110875)
