#include "core/cyclotomic.hpp"

#include <flint/arb.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include <cctype>
#include <map>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace voa::core {

// ---------------------------------------------------------------- fields
CycloField::CycloField(ulong N) : N_(N) {
    if (N == 0) throw std::invalid_argument("CycloField: N must be >= 1");
    fmpz_poly_t phi;
    fmpz_poly_init(phi);
    fmpz_poly_cyclotomic(phi, N);
    fmpq_poly_t q;
    fmpq_poly_init(q);
    fmpq_poly_set_fmpz_poly(q, phi);
    nf_init(nf_, q);
    degree_ = fmpz_poly_degree(phi);
    fmpq_poly_clear(q);
    fmpz_poly_clear(phi);
}

CycloField::~CycloField() { nf_clear(nf_); }

FieldPtr CycloField::get(ulong N) {
    static std::mutex mu;
    static std::map<ulong, FieldPtr> cache;
    std::lock_guard<std::mutex> lock(mu);
    auto it = cache.find(N);
    if (it != cache.end()) return it->second;
    FieldPtr f(new CycloField(N));
    cache.emplace(N, f);
    return f;
}

FieldPtr common_field(const FieldPtr& a, const FieldPtr& b) {
    if (a->N() == b->N()) return a;
    return CycloField::get(std::lcm(a->N(), b->N()));
}

// ---------------------------------------------------------------- element basics
Cyclo::Cyclo(FieldPtr K) : K_(std::move(K)) {
    nf_elem_init(x_, K_->nf());
    nf_elem_zero(x_, K_->nf());
}

Cyclo::Cyclo(FieldPtr K, long n) : Cyclo(std::move(K)) { nf_elem_set_si(x_, n, K_->nf()); }

Cyclo::Cyclo(FieldPtr K, const Fmpq& q) : Cyclo(std::move(K)) { nf_elem_set_fmpq(x_, q.get(), K_->nf()); }

Cyclo::Cyclo(const Cyclo& o) : K_(o.K_) {
    nf_elem_init(x_, K_->nf());
    nf_elem_set(x_, o.x_, K_->nf());
}

Cyclo::Cyclo(Cyclo&& o) noexcept : K_(o.K_) {
    nf_elem_init(x_, K_->nf());
    nf_elem_swap(x_, o.x_, K_->nf());
}

Cyclo& Cyclo::operator=(const Cyclo& o) {
    if (this == &o) return *this;
    if (K_ != o.K_) {
        nf_elem_clear(x_, K_->nf());
        K_ = o.K_;
        nf_elem_init(x_, K_->nf());
    }
    nf_elem_set(x_, o.x_, K_->nf());
    return *this;
}

Cyclo& Cyclo::operator=(Cyclo&& o) noexcept {
    if (this == &o) return *this;
    if (K_ != o.K_) {
        nf_elem_clear(x_, K_->nf());
        K_ = o.K_;
        nf_elem_init(x_, K_->nf());
    }
    nf_elem_swap(x_, o.x_, K_->nf());
    return *this;
}

Cyclo::~Cyclo() { nf_elem_clear(x_, K_->nf()); }

namespace {
void same_field(const Cyclo& a, const Cyclo& b) {
    if (a.field() != b.field())
        throw std::invalid_argument("cyclotomic elements of different fields Q(ζ_" + std::to_string(a.N()) +
                                    ") and Q(ζ_" + std::to_string(b.N()) + "): lift them first");
}
}  // namespace

Cyclo Cyclo::operator+(const Cyclo& o) const { same_field(*this, o); Cyclo r(K_); nf_elem_add(r.x_, x_, o.x_, K_->nf()); return r; }
Cyclo Cyclo::operator-(const Cyclo& o) const { same_field(*this, o); Cyclo r(K_); nf_elem_sub(r.x_, x_, o.x_, K_->nf()); return r; }
Cyclo Cyclo::operator*(const Cyclo& o) const { same_field(*this, o); Cyclo r(K_); nf_elem_mul(r.x_, x_, o.x_, K_->nf()); return r; }
Cyclo Cyclo::operator/(const Cyclo& o) const {
    same_field(*this, o);
    if (o.is_zero()) throw std::domain_error("cyclotomic division by zero");
    Cyclo r(K_);
    nf_elem_div(r.x_, x_, o.x_, K_->nf());
    return r;
}
Cyclo Cyclo::operator-() const { Cyclo r(K_); nf_elem_neg(r.x_, x_, K_->nf()); return r; }
Cyclo& Cyclo::operator+=(const Cyclo& o) { same_field(*this, o); nf_elem_add(x_, x_, o.x_, K_->nf()); return *this; }
Cyclo& Cyclo::operator-=(const Cyclo& o) { same_field(*this, o); nf_elem_sub(x_, x_, o.x_, K_->nf()); return *this; }
Cyclo& Cyclo::operator*=(const Cyclo& o) { same_field(*this, o); nf_elem_mul(x_, x_, o.x_, K_->nf()); return *this; }

Cyclo Cyclo::pow(ulong e) const {
    Cyclo r(K_);
    nf_elem_pow(r.x_, x_, e, K_->nf());
    return r;
}

bool Cyclo::operator==(const Cyclo& o) const {
    if (K_ != o.K_) {
        const FieldPtr M = common_field(K_, o.K_);
        return lift(M) == o.lift(M);
    }
    return nf_elem_equal(x_, o.x_, K_->nf()) != 0;
}

bool Cyclo::is_zero() const { return nf_elem_is_zero(x_, K_->nf()) != 0; }
bool Cyclo::is_one() const { return nf_elem_is_one(x_, K_->nf()) != 0; }

bool Cyclo::is_rational(Fmpq* out) const {
    if (nf_elem_is_rational(x_, K_->nf()) == 0) return false;
    if (out != nullptr) {
        const auto c = coefficients();
        *out = c.empty() ? Fmpq(0) : c[0];
    }
    return true;
}

// ---------------------------------------------------------------- power basis
std::vector<Fmpq> Cyclo::coefficients() const {
    fmpq_poly_t p;
    fmpq_poly_init(p);
    nf_elem_get_fmpq_poly(p, x_, K_->nf());
    std::vector<Fmpq> c(static_cast<size_t>(K_->degree()));
    for (slong i = 0; i < K_->degree(); ++i) fmpq_poly_get_coeff_fmpq(c[static_cast<size_t>(i)].get(), p, i);
    fmpq_poly_clear(p);
    return c;
}

Cyclo Cyclo::from_coefficients(FieldPtr K, const std::vector<Fmpq>& c) {
    if (static_cast<slong>(c.size()) != K->degree())
        throw std::invalid_argument("Q(ζ_" + std::to_string(K->N()) + ") needs " + std::to_string(K->degree()) +
                                    " power-basis coefficients, got " + std::to_string(c.size()));
    fmpq_poly_t p;
    fmpq_poly_init(p);
    for (size_t i = 0; i < c.size(); ++i) fmpq_poly_set_coeff_fmpq(p, static_cast<slong>(i), c[i].get());
    Cyclo r(std::move(K));
    nf_elem_set_fmpq_poly(r.x_, p, r.K_->nf());
    fmpq_poly_clear(p);
    return r;
}

nlohmann::json Cyclo::to_json() const {
    nlohmann::json c = nlohmann::json::array();
    for (const auto& q : coefficients()) c.push_back(q.str());
    return {{"N", K_->N()}, {"c", c}};
}

Cyclo Cyclo::from_json(const nlohmann::json& j) {
    const auto K = CycloField::get(j.at("N").get<ulong>());
    std::vector<Fmpq> c;
    for (const auto& s : j.at("c")) c.emplace_back(s.get<std::string>());
    return from_coefficients(K, c);
}

std::string Cyclo::str() const {
    std::ostringstream os;
    bool first = true;
    const auto c = coefficients();
    for (size_t k = 0; k < c.size(); ++k) {
        if (c[k].is_zero()) continue;
        if (!first) os << " + ";
        first = false;
        os << c[k].str();
        if (k > 0) os << "*z^" << k;
    }
    if (first) os << "0";
    os << "  [z = ζ_" << K_->N() << "]";
    return os.str();
}

// ---------------------------------------------------------------- substitution ζ -> ζ^k
namespace {
// p(x) -> p(x^k) mod (x^M - 1), M = the target field's N; then reduced mod Φ_M by nf.
void substitute(nf_elem_t out, const fmpq_poly_t p, long k, ulong M, const nf_struct* nf) {
    fmpq_poly_t q;
    fmpq_poly_init(q);
    fmpq_t c;
    fmpq_init(c);
    const slong deg = fmpq_poly_degree(p);
    for (slong i = 0; i <= deg; ++i) {
        fmpq_poly_get_coeff_fmpq(c, p, i);
        if (fmpq_is_zero(c)) continue;
        long e = (static_cast<long>(i) * k) % static_cast<long>(M);
        if (e < 0) e += static_cast<long>(M);
        fmpq_t old;
        fmpq_init(old);
        fmpq_poly_get_coeff_fmpq(old, q, e);
        fmpq_add(old, old, c);
        fmpq_poly_set_coeff_fmpq(q, e, old);
        fmpq_clear(old);
    }
    nf_elem_set_fmpq_poly(out, q, nf);
    fmpq_clear(c);
    fmpq_poly_clear(q);
}
}  // namespace

Cyclo Cyclo::galois(long k) const {
    const long N = static_cast<long>(K_->N());
    if (std::gcd(((k % N) + N) % N, N) != 1 && N > 1)
        throw std::invalid_argument("galois: k must be coprime to N");
    fmpq_poly_t p;
    fmpq_poly_init(p);
    nf_elem_get_fmpq_poly(p, x_, K_->nf());
    Cyclo r(K_);
    substitute(r.x_, p, k, K_->N(), K_->nf());
    fmpq_poly_clear(p);
    return r;
}

Cyclo Cyclo::lift(const FieldPtr& M) const {
    if (M == K_) return *this;
    if (M->N() % K_->N() != 0)
        throw std::invalid_argument("lift: Q(ζ_" + std::to_string(K_->N()) + ") is not inside Q(ζ_" +
                                    std::to_string(M->N()) + ")");
    fmpq_poly_t p;
    fmpq_poly_init(p);
    nf_elem_get_fmpq_poly(p, x_, K_->nf());
    Cyclo r(M);
    substitute(r.x_, p, static_cast<long>(M->N() / K_->N()), M->N(), M->nf());
    fmpq_poly_clear(p);
    return r;
}

bool Cyclo::descend(const FieldPtr& n, Cyclo* out) const {
    if (n == K_) { if (out) *out = *this; return true; }
    if (K_->N() % n->N() != 0)
        throw std::invalid_argument("descend: Q(ζ_" + std::to_string(n->N()) + ") is not a subfield of Q(ζ_" +
                                    std::to_string(K_->N()) + ")");
    // Solve x = Σ_k c_k ζ_n^k (k < φ(n)) over Q: columns = lifts of the power basis of the subfield.
    const slong rows = K_->degree(), cols = n->degree();
    fmpq_mat_t A, B;
    fmpq_mat_init(A, rows, cols + 1);
    for (slong k = 0; k < cols; ++k) {
        const auto c = zeta_pow(n, k).lift(K_).coefficients();
        for (slong i = 0; i < rows; ++i) fmpq_set(fmpq_mat_entry(A, i, k), c[static_cast<size_t>(i)].get());
    }
    const auto xc = coefficients();
    for (slong i = 0; i < rows; ++i) fmpq_set(fmpq_mat_entry(A, i, cols), xc[static_cast<size_t>(i)].get());
    // Row-reduce the augmented matrix; consistent iff no pivot lands in the last column.
    fmpq_mat_init(B, rows, cols + 1);
    const slong rank = fmpq_mat_rref(B, A);
    bool consistent = true;
    std::vector<Fmpq> sol(static_cast<size_t>(cols));
    for (slong i = 0; i < rank; ++i) {
        slong piv = 0;
        while (piv <= cols && fmpq_is_zero(fmpq_mat_entry(B, i, piv))) ++piv;
        if (piv == cols) { consistent = false; break; }
        fmpq_set(sol[static_cast<size_t>(piv)].get(), fmpq_mat_entry(B, i, cols));  // rref: pivot entries are 1
    }
    fmpq_mat_clear(B);
    fmpq_mat_clear(A);
    if (!consistent) return false;
    Cyclo y = from_coefficients(n, sol);
    if (y.lift(K_) != *this) return false;  // paranoia: the subfield basis is independent, so this holds
    if (out) *out = std::move(y);
    return true;
}

Cyclo Cyclo::zeta_pow(FieldPtr K, long k) {
    const long N = static_cast<long>(K->N());
    long e = k % N;
    if (e < 0) e += N;
    fmpq_poly_t p;
    fmpq_poly_init(p);
    fmpq_poly_set_coeff_si(p, e, 1);
    Cyclo r(std::move(K));
    nf_elem_set_fmpq_poly(r.x_, p, r.K_->nf());
    fmpq_poly_clear(p);
    return r;
}

Cyclo Cyclo::root_of_unity(FieldPtr K, const Fmpq& q) {
    // q = a/b; e^{2πi a/b} = ζ_N^{a N / b} needs b | N.
    Fmpz a(fmpq_numref(q.get())), b(fmpq_denref(q.get()));
    const ulong bu = fmpz_get_ui(b.get());
    if (K->N() % bu != 0)
        throw std::invalid_argument("root_of_unity: e^{2πi " + q.str() + "} is not in Q(ζ_" + std::to_string(K->N()) + ")");
    const long e = static_cast<long>(fmpz_fdiv_ui(a.get(), bu) * (K->N() / bu));
    return zeta_pow(std::move(K), e);
}

// ---------------------------------------------------------------- numerics
void Cyclo::to_acb(acb_t out, slong prec) const {
    const slong wp = prec + 16;
    const auto c = coefficients();
    acb_t z, zk, term;
    acb_init(z);
    acb_init(zk);
    acb_init(term);
    arb_t t;
    arb_init(t);
    fmpq_t frac;
    fmpq_init(frac);
    // ζ_N = e^{2πi/N} = exp(πi · 2/N)
    fmpq_set_si(frac, 2, K_->N());
    arb_set_fmpq(t, frac, wp);
    acb_set_arb(z, t);
    acb_exp_pi_i(z, z, wp);
    acb_zero(out);
    acb_one(zk);
    for (size_t k = 0; k < c.size(); ++k) {
        if (!c[k].is_zero()) {
            arb_set_fmpq(t, c[k].get(), wp);
            acb_mul_arb(term, zk, t, wp);
            acb_add(out, out, term, wp);
        }
        acb_mul(zk, zk, z, wp);
    }
    acb_set_round(out, out, prec);
    fmpq_clear(frac);
    arb_clear(t);
    acb_clear(term);
    acb_clear(zk);
    acb_clear(z);
}

int Cyclo::real_sign() const {
    if (is_zero()) return 0;
    if (!is_real()) throw std::domain_error("real_sign of a non-real element");
    acb_t v;
    acb_init(v);
    for (slong prec = 64; prec <= 1 << 16; prec *= 2) {
        to_acb(v, prec);
        if (arb_is_positive(acb_realref(v))) { acb_clear(v); return 1; }
        if (arb_is_negative(acb_realref(v))) { acb_clear(v); return -1; }
    }
    acb_clear(v);
    throw std::runtime_error("real_sign: could not separate a nonzero element from 0");
}

// ---------------------------------------------------------------- Anyon Atlas syntax
std::vector<AtlasTerm> parse_atlas_terms(const std::string& expr) {
    std::vector<AtlasTerm> terms;
    size_t i = 0;
    const size_t n = expr.size();
    auto skip = [&] { while (i < n && std::isspace(static_cast<unsigned char>(expr[i]))) ++i; };
    auto read_int = [&](std::string& out) {
        const size_t s = i;
        while (i < n && std::isdigit(static_cast<unsigned char>(expr[i]))) ++i;
        out = expr.substr(s, i - s);
        return !out.empty();
    };
    auto fail = [&](const char* why) {
        throw std::invalid_argument(std::string("Atlas expression '") + expr + "': " + why + " at " + std::to_string(i));
    };
    skip();
    if (i == n) fail("empty");
    bool first = true;
    while (true) {
        skip();
        int sign = 1;
        if (i < n && (expr[i] == '+' || expr[i] == '-')) {
            sign = expr[i] == '-' ? -1 : 1;
            ++i;
            skip();
        } else if (!first) {
            fail("expected + or -");
        }
        first = false;
        AtlasTerm t;
        std::string num;
        bool have_coeff = false;
        if (read_int(num)) {
            have_coeff = true;
            skip();
            if (i < n && expr[i] == '*') {
                ++i;
                skip();
            } else {
                t.coeff = Fmpz(num);
                if (sign < 0) fmpz_neg(t.coeff.get(), t.coeff.get());
                t.exponent = Fmpq(0);
                terms.push_back(std::move(t));
                skip();
                if (i == n) break;
                continue;
            }
        }
        if (!(i + 1 < n && expr[i] == 'E' && expr[i + 1] == '(')) fail("expected E(p/q)");
        i += 2;
        skip();
        int esign = 1;
        if (i < n && expr[i] == '-') { esign = -1; ++i; }
        std::string p, q;
        if (!read_int(p)) fail("expected the numerator of E(p/q)");
        skip();
        if (i < n && expr[i] == '/') {
            ++i;
            skip();
            if (!read_int(q)) fail("expected the denominator of E(p/q)");
        } else {
            q = "1";
        }
        skip();
        if (!(i < n && expr[i] == ')')) fail("expected ')'");
        ++i;
        t.coeff = have_coeff ? Fmpz(num) : Fmpz(1);
        if (sign < 0) fmpz_neg(t.coeff.get(), t.coeff.get());
        Fmpq e((esign < 0 ? "-" : "") + p + "/" + q);
        t.exponent = e.mod(Fmpq(1));
        terms.push_back(std::move(t));
        skip();
        if (i == n) break;
    }
    return terms;
}

ulong atlas_conductor(const std::vector<AtlasTerm>& terms) {
    ulong N = 1;
    for (const auto& t : terms) N = std::lcm(N, fmpz_get_ui(fmpq_denref(t.exponent.get())));
    return N;
}

Cyclo atlas_to_cyclo(const std::vector<AtlasTerm>& terms, const FieldPtr& K) {
    Cyclo r(K);
    for (const auto& t : terms) {
        Fmpq cq;
        fmpq_set_fmpz_frac(cq.get(), t.coeff.get(), Fmpz(1).get());
        r += Cyclo::root_of_unity(K, t.exponent) * Cyclo(K, cq);
    }
    return r;
}

}  // namespace voa::core
