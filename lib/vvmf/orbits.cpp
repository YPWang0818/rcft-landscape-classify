#include "vvmf/orbits.hpp"

#include <map>

namespace voa::vvmf {

OrbitMaps orbit_maps(const std::vector<std::vector<int>>& automorphisms, int n_selfdual, int n_pairs,
                     const std::vector<std::pair<int, int>>& coords) {
    const int n = static_cast<int>(coords.size());
    std::vector<int> id(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) id[static_cast<size_t>(i)] = i;
    OrbitMaps out;
    out.maps.push_back(id);
    std::map<std::pair<int, int>, int> index;
    for (int i = 0; i < n; ++i) index[coords[static_cast<size_t>(i)]] = i;
    const int last_row = n_selfdual + n_pairs;  // rows 0..last_row; a conjugate (position > last_row) shares its pair's row
    std::set<std::vector<int>> seen{id};
    for (const auto& sigma : automorphisms) {
        std::vector<int> m(static_cast<size_t>(n));
        bool ok = true;
        for (int i = 0; i < n && ok; ++i) {
            const auto [j, t] = coords[static_cast<size_t>(i)];
            if (j < 0 || j >= static_cast<int>(sigma.size())) { ok = false; break; }
            const int pos = sigma[static_cast<size_t>(j)];
            const int row = pos > last_row ? pos - n_pairs : pos;
            const auto it = index.find({row, t});
            if (it == index.end()) ok = false;
            else m[static_cast<size_t>(i)] = it->second;
        }
        if (ok) {  // a permutation of the coordinates?
            std::vector<int> sorted = m;
            std::sort(sorted.begin(), sorted.end());
            ok = sorted == id;
        }
        if (!ok) return OrbitMaps{{id}};  // cannot occur for an automorphism: make no reduction at all
        if (seen.insert(m).second) out.maps.push_back(std::move(m));
    }
    return out;
}

}  // namespace voa::vvmf
