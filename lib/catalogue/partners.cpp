#include <filesystem>
#include "catalogue/partners.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <set>

#include "core/md_ops.hpp"
#include "nlohmann/json.hpp"

namespace voa::catalogue {

using core::Fmpq;
using nlohmann::json;

namespace {

struct Factor {
    std::int64_t id;
    std::string name, md_key;
    Fmpq c;
    int rank;
    std::vector<int> row_map;  // module -> canonical position of its datum
};

Fmpq mod1(const Fmpq& h) {
    core::Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(h.get()), fmpq_denref(h.get()));
    Fmpq f;
    fmpq_set_fmpz_frac(f.get(), fl.get(), core::Fmpz(1).get());
    return h - f;
}

}  // namespace

namespace {
// the modules of one theory: (h, series)
std::vector<std::pair<Fmpq, std::vector<core::Fmpz>>> theory_modules(engine::Db& cat, std::int64_t id) {
    std::vector<std::pair<Fmpq, std::vector<core::Fmpz>>> out;
    engine::Stmt st(cat, "SELECT h, series FROM module_character WHERE theory_id = ? ORDER BY module");
    st.bind(1, id);
    while (st.step()) {
        std::vector<core::Fmpz> s;
        for (const auto& x : json::parse(st.col_text(1))) s.push_back(x.is_string() ? core::Fmpz(x.get<std::string>()) : core::Fmpz(x.get<long>()));
        out.emplace_back(Fmpq(st.col_text(0)), std::move(s));
    }
    return out;
}

void fill_rows(engine::Db& cat, Partner& p) {  // product order: the first factor's module index varies slowest
    std::vector<std::pair<Fmpq, std::vector<core::Fmpz>>> acc{{Fmpq(0), {core::Fmpz(1)}}};
    size_t depth = 0;
    for (auto id : p.theory_ids) {
        const auto mods = theory_modules(cat, id);
        depth = depth == 0 ? mods.at(0).second.size() : std::min(depth, mods.at(0).second.size());
        std::vector<std::pair<Fmpq, std::vector<core::Fmpz>>> nx;
        for (const auto& [ha, sa] : acc)
            for (const auto& [hb, sb] : mods) {
                const size_t n = std::max<size_t>(1, std::min(depth, sb.size()));
                std::vector<core::Fmpz> s(n);
                for (size_t i = 0; i < sa.size() && i < n; ++i)
                    for (size_t j = 0; i + j < n && j < sb.size(); ++j) fmpz_addmul(s[i + j].get(), sa[i].get(), sb[j].get());
                nx.emplace_back(ha + hb, std::move(s));
            }
        acc = std::move(nx);
    }
    for (auto& [h, s] : acc) {
        s.resize(depth);
        p.h.push_back(h);
        p.rows.push_back(std::move(s));
    }
}
}  // namespace

std::vector<Partner> find_partners(engine::Db& cat, const core::ModularData& target, const Fmpq& c, const PartnerOptions& opt) {
    std::vector<Partner> out;
    const core::ModularData conj = core::conjugate(target);
    const core::CanonicalForm cf_conj = core::canonical_after_descent(conj);
    const int r = target.rank;
    std::vector<Fmpq> want;  // twists of the conjugate, sorted
    for (const auto& h : conj.h) want.push_back(mod1(h));
    std::sort(want.begin(), want.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
    // theories with known modular data
    std::vector<Factor> pool;
    {
        // The families are filtered first, then the equal characters: a theory whose earlier twin is of a skipped
        // family stands for their characters.
        engine::Stmt st(cat, "SELECT id, name, c, md_content_key, row_map, n_modules, family, same_characters_as FROM theory "
                            "WHERE md_content_key IS NOT NULL ORDER BY id");
        std::set<std::int64_t> classes;  // the sets of equal characters that have a theory in the pool (by their first theory)
        while (st.step()) {
            if (std::find(opt.skip_families.begin(), opt.skip_families.end(), st.col_text(6)) != opt.skip_families.end()) continue;
            const std::int64_t cls = st.col_null(7) ? st.col_int(0) : st.col_int(7);
            if (!classes.insert(cls).second && !opt.with_same_characters) continue;
            Factor f{st.col_int(0), st.col_text(1), st.col_text(3), Fmpq(st.col_text(2)), static_cast<int>(st.col_int(5)), {}};
            for (const auto& x : json::parse(st.col_text(4))) f.row_map.push_back(x.get<int>());
            if (r % f.rank == 0) pool.push_back(std::move(f));
        }
    }
    std::map<std::string, core::ModularData> mds;  // content key -> data (canonical order)
    auto md_of = [&](const std::string& key) -> const core::ModularData& {
        auto it = mds.find(key);
        if (it == mds.end()) {
            engine::Stmt st(cat, "SELECT record FROM modular_datum WHERE content_key = ?");
            st.bind(1, key);
            if (!st.step()) throw std::runtime_error("catalogue: no modular_datum row for " + key);
            it = mds.emplace(key, core::modular_data_from_normalised(json::parse(st.col_text(0)))).first;
        }
        return it->second;
    };
    auto twists_ok = [&](const std::vector<const Factor*>& fs) {  // multiset of sums of factor twists
        std::vector<Fmpq> s{Fmpq(0)};
        for (const auto* f : fs) {
            const auto& md = md_of(f->md_key);
            std::vector<Fmpq> nx;
            for (const auto& a : s)
                for (const auto& h : md.h) nx.push_back(mod1(a + h));
            s = std::move(nx);
        }
        std::sort(s.begin(), s.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
        return s == want;
    };
    for (int total : opt.totals) {
        const Fmpq ct = Fmpq(total) - c;
        if (fmpq_sgn(ct.get()) <= 0) continue;
        // singles
        for (const auto& f : pool)
            if (f.rank == r && f.c == ct && f.md_key == cf_conj.key) {
                Partner p;
                p.theory_ids = {f.id};
                p.names = {f.name};
                p.c = ct;
                p.total = total;
                for (int pos : f.row_map) p.row_map.push_back(cf_conj.order[static_cast<size_t>(pos)]);
                out.push_back(std::move(p));
            }
        // products of 2 .. max_factors theories of rank >= 2, nondecreasing pool index
        std::vector<const Factor*> pick;
        std::function<void(size_t, Fmpq, int)> rec = [&](size_t start, Fmpq csum, int rprod) {
            if (pick.size() >= 2 && csum == ct && rprod == r) {
                if (!twists_ok(pick)) return;
                core::ModularData prod = md_of(pick[0]->md_key);
                for (size_t i = 1; i < pick.size(); ++i) prod = core::deligne_product(prod, md_of(pick[i]->md_key));
                const core::CanonicalForm cf = core::canonical_after_descent(prod);
                if (cf.key != cf_conj.key) return;
                Partner p;
                p.c = ct;
                p.total = total;
                for (const auto* f : pick) {
                    p.theory_ids.push_back(f->id);
                    p.names.push_back(f->name);
                }
                // module tuple (first factor slowest) -> product label (canonical positions combined) -> target
                std::vector<int> lab{0};
                for (const auto* f : pick) {
                    std::vector<int> nl;
                    for (int l : lab)
                        for (size_t m = 0; m < f->row_map.size(); ++m) nl.push_back(l * f->rank + f->row_map[m]);
                    lab = std::move(nl);
                }
                for (int l : lab) p.row_map.push_back(cf_conj.order[static_cast<size_t>(cf.position[static_cast<size_t>(l)])]);
                out.push_back(std::move(p));
                return;
            }
            if (static_cast<int>(pick.size()) == opt.max_factors) return;
            for (size_t i = start; i < pool.size(); ++i) {
                const Factor& f = pool[i];
                if (f.rank < 2 || rprod * f.rank > r || r % (rprod * f.rank) != 0) continue;
                const Fmpq cs = csum + f.c;
                if (ct < cs) continue;
                if (pick.size() + 1 == static_cast<size_t>(opt.max_factors) && !(cs == ct)) continue;
                pick.push_back(&f);
                rec(i, cs, rprod * f.rank);
                pick.pop_back();
            }
        };
        rec(0, Fmpq(0), 1);
    }
    for (auto& p : out) fill_rows(cat, p);
    return out;
}

std::string default_catalogue_path(const std::string& dir) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (fs::exists(fs::path(dir) / "current.db", ec)) return (fs::path(dir) / "current.db").string();
    long best = -1;
    std::string out;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        const std::string n = e.path().filename().string();
        if (n.rfind("catalogue-", 0) != 0 || n.size() < 14 || n.substr(n.size() - 3) != ".db") continue;
        const std::string num = n.substr(10, n.size() - 13);
        if (num.empty() || num.find_first_not_of("0123456789") != std::string::npos) continue;
        if (const long k = std::stol(num); k > best) {
            best = k;
            out = e.path().string();
        }
    }
    return out;
}

}  // namespace voa::catalogue
