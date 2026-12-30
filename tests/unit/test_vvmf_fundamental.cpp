#include <cstdlib>
#include <fstream>
#include <iostream>

#include "doctest/doctest.h"
#include "nlohmann/json.hpp"
#include "vvmf/fundamental.hpp"

using namespace voa::vvmf;
using nlohmann::json;

namespace {
json golden() {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    REQUIRE(in.good());
    return json::parse(in);
}
}  // namespace

TEST_CASE("fundamental matrix from S' reproduces the reference Lambda and chi exactly") {
    int checked = 0;
    const json g = golden();
    for (const auto& e : g.at("data")) {
        if (!e.contains("fundamental_matrix")) continue;
        CAPTURE(e.at("name").get<std::string>());
        const ReducedData R = reduced_from_spec(e.at("reduced"));
        const FundamentalMatrix fm = fundamental_matrix(R);
        REQUIRE_MESSAGE(fm.ok(), fm.failure);
        const auto& want = e.at("fundamental_matrix");
        for (size_t j = 0; j < fm.Lam.size(); ++j) CHECK(fm.Lam[j] == Fmpq(want.at("Lambda")[j].get<std::string>()));
        for (size_t i = 0; i < fm.chi.size(); ++i)
            for (size_t j = 0; j < fm.chi.size(); ++j)
                CHECK(fm.chi[i][j] == Fmpq(want.at("chi")[i][j].get<std::string>()));
        CHECK(fm.mult.a_minus == want.at("multiplicities").at("S")[1].get<int>());
        ++checked;
    }
    CHECK(checked == 6);
}

TEST_CASE("SU(2)_4 at c = 10: reference weight convention vs h = 1 for the non-vacuum twist-0 row") {
    const json g = golden();
    for (const auto& e : g.at("data")) {
        if (e.contains("fundamental_matrix")) continue;  // the reference failure case
        json spec = e.at("reduced");
        const ReducedData ref = reduced_from_spec(spec);
        const FundamentalMatrix fl = fundamental_matrix(ref);
        for (size_t j = 1; j < spec.at("h").size(); ++j)
            if (spec.at("h")[j] == "0") spec["h"][j] = "1";
        const ReducedData ours = reduced_from_spec(spec);
        const FundamentalMatrix fo = fundamental_matrix(ours);
        std::cerr << e.at("name").get<std::string>() << "\n  reference weights: " << (fl.ok() ? "ok " + fl.rule : fl.failure)
                  << "\n  h = 1 convention: " << (fo.ok() ? "ok " + fo.rule : fo.failure) << "\n";
        CHECK(fo.ok());
    }
}

#include "core/canonical.hpp"
#include "core/modular_data.hpp"

TEST_CASE("fundamental matrix from exact Atlas data equals the reference one (rows matched by twist)") {
    std::ifstream in(std::string(std::getenv("VOA_GOLDEN_DIR") ? std::getenv("VOA_GOLDEN_DIR") : "tests/golden") + "/atlas/sample.json");
    const json sample = json::parse(in).at("records");
    const json g = golden();
    const std::vector<std::tuple<std::string, std::string, std::string>> cases = {
        {"B03-00019", "33/2", "B03-00019@33/2"}, {"B03-00002", "160/7", "B03-00002@160/7"}, {"B04-00049", "17", "B04-00049@17"}};
    for (const auto& [atlas, c, ref_name] : cases) {
        CAPTURE(atlas);
        json rec;
        for (const auto& r : sample)
            if (r.at("id") == atlas) rec = r;
        REQUIRE_FALSE(rec.is_null());
        json leg;
        for (const auto& e : g.at("data"))
            if (e.at("name").get<std::string>().find(ref_name) != std::string::npos) leg = e;
        REQUIRE_FALSE(leg.is_null());
        const auto md = voa::core::modular_data_from_atlas(rec);
        const auto cf = voa::core::canonical_form(md);
        const auto mdc = voa::core::relabel(md, cf.order);
        const ReducedData R = reduced_from_modular(mdc, cf.n_selfdual, cf.n_pairs, Fmpq(c));
        const FundamentalMatrix fm = fundamental_matrix(R);
        REQUIRE_MESSAGE(fm.ok(), fm.failure);
        // rows matched by twist h (distinct in these data)
        const auto& lh = leg.at("h");
        std::vector<size_t> pi(R.h.size());
        for (size_t i = 0; i < R.h.size(); ++i)
            for (size_t k = 0; k < lh.size(); ++k)
                if (Fmpq(lh[k].get<std::string>()) == R.h[i]) pi[i] = k;
        const auto& want = leg.at("fundamental_matrix");
        for (size_t i = 0; i < R.h.size(); ++i) {
            CHECK(fm.Lam[i] == Fmpq(want.at("Lambda")[pi[i]].get<std::string>()));
            for (size_t j = 0; j < R.h.size(); ++j)
                CHECK(fm.chi[i][j] == Fmpq(want.at("chi")[pi[i]][pi[j]].get<std::string>()));
        }
    }
}

#include "vvmf/certificate.hpp"

TEST_CASE("xi certificate: exact Atlas S passes at 1e-30, a wrong S' fails, the reference S' is only 1e-28 accurate") {
    std::ifstream in(std::string(std::getenv("VOA_GOLDEN_DIR") ? std::getenv("VOA_GOLDEN_DIR") : "tests/golden") + "/atlas/sample.json");
    const json sample = json::parse(in).at("records");
    for (const auto& [atlas, c] : std::vector<std::pair<std::string, std::string>>{{"B03-00019", "33/2"}, {"B03-00002", "160/7"}, {"B04-00049", "17"}}) {
        CAPTURE(atlas);
        json rec;
        for (const auto& r : sample)
            if (r.at("id") == atlas) rec = r;
        const auto md = voa::core::modular_data_from_atlas(rec);
        const auto cf = voa::core::canonical_form(md);
        ReducedData R = reduced_from_modular(voa::core::relabel(md, cf.order), cf.n_selfdual, cf.n_pairs, Fmpq(c));
        const FundamentalMatrix fm = fundamental_matrix(R);
        REQUIRE(fm.ok());
        const XiCertificate cert = xi_certificate(R, fm);
        CAPTURE(cert.to_json().dump());
        CHECK(cert.pass);
        CHECK(cert.max_residual < 1e-100);  // exact S at 768 bits: the residual is the arithmetic, not S
        CHECK_FALSE(cert.rigorous);
        arb_neg(R.Sp.at(0, 1), R.Sp.at(0, 1));  // negative control
        arb_neg(R.Sp.at(1, 0), R.Sp.at(1, 0));
        CHECK_FALSE(xi_certificate(R, fm).pass);
    }
    // the reference fixtures carry S' from a ~1e-28-accurate computation: consistent at that level only
    const json g = golden();
    for (const auto& e : g.at("data")) {
        if (!e.contains("fundamental_matrix")) continue;
        const ReducedData R = reduced_from_spec(e.at("reduced"));
        const FundamentalMatrix fm = fundamental_matrix(R);
        REQUIRE(fm.ok());
        CertificateOptions o;
        o.threshold = 1e-20;
        CHECK(xi_certificate(R, fm, o).pass);
    }
}
