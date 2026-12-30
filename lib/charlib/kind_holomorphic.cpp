// charlib kind "holomorphic": the N_P = 1 classification.
//   {"kind": "holomorphic", "c": 8 | 16 | 24, "V1": "<weight-one Lie algebra>"}
// c = 8: V_{E8} (V1 "E8,1"); c = 16: V_{E8}^2 (V1 "E8,1^2") and V_{D16^+} (V1 "D16,1"); c = 24: the 71 theories
// of Schellekens' list (A.N. Schellekens, hep-th/9205072, Table 1; complete by van Ekeren-Moeller-Scheithauer,
// arXiv:1507.08142, Thm 6.4), named by V1 as in table_gluing.SCHELLEKENS_LIST of an earlier Python implementation ("" = V^natural,
// "U1^24" = Leech). One module, h = 0, character E4^{c/8}/eta^c, at c = 24 with constant term N = dim V1
// (J + N). The character does not determine the theory (the spec does).
#include <regex>
#include <stdexcept>

#include "charlib/charlib.hpp"
#include "charlib/holomorphic.hpp"

namespace voa::charlib {

const std::vector<std::string>& schellekens_list() {
    static const std::vector<std::string> L = {
        "", "U1^24", "A1,4^12", "D4,12 A2,6", "C4,10", "A1,2^16", "A2,3^6", "A3,4^3 A1,2",
        "A5,6 C2,3 A1,2", "A4,5^2", "D5,8 A1,2", "A6,7", "C2,2^6", "D4,4 A2,2^4", "F4,6 A2,2",
        "A1,1^24", "A3,2^4 A1,1^4", "A5,3 D4,3 A1,1^3", "A7,4 A1,1^3", "D5,4 C3,2 A1,1^2",
        "D6,5 A1,1^2", "C5,3 G2,2 A1,1", "C4,2 A4,2^2", "B3,2^4", "A2,1^12", "D4,2^2 C2,1^4",
        "A5,2^2 C2,1 A2,1^2", "A8,3 A2,1^2", "E6,4 C2,1 A2,1", "B4,2^3", "A3,1^8",
        "D5,2^2 A3,1^2", "E6,3 G2,1^3", "A7,2 C3,1^2 A3,1", "D7,3 A3,1 G2,1", "C7,2 A3,1",
        "A8,2 F4,2", "A4,1^6", "C4,1^4", "D6,2 C4,1 B3,1^2", "A9,2 A4,1 B3,1", "B6,2^2",
        "D4,1^6", "A5,1^4 D4,1", "E6,2 C5,1 A5,1", "E7,3 A5,1", "A6,1^4", "D8,2 B4,1^2",
        "C6,1^2 B4,1", "A7,1^2 D5,1^2", "D9,2 A7,1", "A8,1^3", "C8,1 F4,1^2", "E7,2 B5,1 F4,1",
        "D6,1^4", "A9,1^2 D6,1", "C10,1 B6,1", "B12,2", "E6,1^4", "A11,1 D7,1 E6,1",
        "A12,1^2", "D8,1^3", "E8,2 B8,1", "A15,1 D9,1", "D10,1 E7,1^2", "A17,1 E7,1",
        "D12,1^2", "A24,1", "E8,1^3", "D16,1 E8,1", "D24,1"};
    return L;
}

AlgebraData algebra_data(const std::string& algebra) {
    AlgebraData d;
    static const std::regex u1(R"(U1(?:\^(\d+))?)"), simple(R"(([A-G])(\d+),(\d+)(?:\^(\d+))?)");
    size_t pos = 0;
    while (pos < algebra.size()) {
        size_t end = algebra.find(' ', pos);
        if (end == std::string::npos) end = algebra.size();
        const std::string f = algebra.substr(pos, end - pos);
        pos = end + 1;
        if (f.empty()) continue;
        std::smatch m;
        if (std::regex_match(f, m, u1)) {
            const long r = m[1].matched ? std::stol(m[1]) : 1;
            d.dim += r;
            d.c = d.c + Fmpq(r);
            continue;
        }
        if (!std::regex_match(f, m, simple)) throw std::invalid_argument("cannot read the algebra factor '" + f + "'");
        const char s = m[1].str()[0];
        const long n = std::stol(m[2]), k = std::stol(m[3]), copies = m[4].matched ? std::stol(m[4]) : 1;
        long dim, hv;
        switch (s) {
            case 'A': dim = n * (n + 2); hv = n + 1; break;
            case 'B': dim = n * (2 * n + 1); hv = 2 * n - 1; break;
            case 'C': dim = n * (2 * n + 1); hv = n + 1; break;
            case 'D': dim = n * (2 * n - 1); hv = 2 * n - 2; break;
            case 'E': dim = n == 6 ? 78 : n == 7 ? 133 : n == 8 ? 248 : 0; hv = n == 6 ? 12 : n == 7 ? 18 : n == 8 ? 30 : 0; break;
            case 'F': dim = n == 4 ? 52 : 0; hv = 9; break;
            case 'G': dim = n == 2 ? 14 : 0; hv = 4; break;
            default: dim = 0; hv = 0;
        }
        if (dim == 0) throw std::invalid_argument("unknown simple Lie algebra in '" + f + "'");
        d.dim += copies * dim;
        d.c = d.c + Fmpq(copies * k * dim, k + hv);
        d.ratios.push_back(Fmpq(hv, k));
    }
    return d;
}

Series holomorphic_series(long c, long N, int n) {
    if (c % 8 || c < 8 || c > 24) throw std::invalid_argument("holomorphic: c must be 8, 16 or 24");
    Series e4(static_cast<size_t>(n));
    if (n > 0) fmpz_one(e4[0].get());
    for (int m = 1; m < n; ++m) {
        Fmpz s3;
        fmpz_divisor_sigma(s3.get(), 3, Fmpz(m).get());
        fmpz_mul_ui(e4[static_cast<size_t>(m)].get(), s3.get(), 240);
    }
    Series s(static_cast<size_t>(n));
    if (n > 0) fmpz_one(s[0].get());
    for (long i = 0; i < c / 8; ++i) s = series_mul(s, e4, n);
    s = series_mul(s, inv_eta_power(c, n), n);
    if (c == 24 && n > 1) fmpz_set_si(s[1].get(), N);  // J + N: the constant term of j is 744
    return s;
}

namespace {

CharTable build_holomorphic(const json& spec, int n) {
    const long c = spec.at("c").get<long>();
    const std::string v1 = spec.at("V1").get<std::string>();
    bool known = false;
    if (c == 8) known = v1 == "E8,1";
    else if (c == 16) known = v1 == "E8,1^2" || v1 == "D16,1";
    else if (c == 24)
        for (const auto& a : schellekens_list()) known = known || a == v1;
    if (!known) throw std::invalid_argument("holomorphic: no holomorphic VOA with c = " + std::to_string(c) + " and V1 = '" + v1 + "'");
    const AlgebraData d = algebra_data(v1);
    if (c < 24 && d.dim != 31 * c) throw std::logic_error("holomorphic: dim V1 must be 31 c below c = 24");
    CharTable t;
    t.c = Fmpq(c);
    Module m;
    m.h = Fmpq(0);
    m.coeffs = holomorphic_series(c, d.dim, n);
    m.label = json{{"V1", v1}};
    m.conj = 0;
    t.modules.push_back(std::move(m));
    return t;
}

}  // namespace

void register_holomorphic_kind() { register_kind("holomorphic", build_holomorphic); }

}  // namespace voa::charlib
