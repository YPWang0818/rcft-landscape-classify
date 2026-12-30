#pragma once
// Orbits of Aut(modular datum) on character vectors (Part I, Sec. 2.6: candidates are orbits
// of Aut). An automorphism sigma (a permutation of the canonical positions) permutes the reduced rows, and so the
// coordinates: a_{j,t} -> a_{sigma(j),t}. A candidate is an orbit; its representative is the lexicographically
// smallest a, its size the number of distinct images. Only representatives are stored.
#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace voa::vvmf {

struct OrbitMaps {
    // The distinct permutations of the coordinates induced by the automorphisms, the identity first:
    // image[m[i]] = a[i]. One map (the identity) when the datum has no stored automorphisms.
    std::vector<std::vector<int>> maps;
    bool trivial() const { return maps.size() <= 1; }
};

// automorphisms: permutations of the canonical positions [vacuum | self-dual | pair representatives | conjugates];
// coords: the (reduced row, t) of each coordinate. An automorphism that does not map the coordinates onto
// themselves cannot occur (sigma preserves h and duality); if one does, no reduction is made (identity only).
OrbitMaps orbit_maps(const std::vector<std::vector<int>>& automorphisms, int n_selfdual, int n_pairs,
                     const std::vector<std::pair<int, int>>& coords);

template <class T>
std::vector<T> orbit_image(const std::vector<int>& m, const std::vector<T>& a) {
    std::vector<T> w(a.size());
    for (size_t i = 0; i < a.size(); ++i) w[static_cast<size_t>(m[i])] = a[i];
    return w;
}

// Is a the smallest vector of its orbit? (early exit: the hot path of the RH selection)
template <class T>
bool is_orbit_representative(const OrbitMaps& om, const std::vector<T>& a) {
    for (size_t k = 1; k < om.maps.size(); ++k)
        if (orbit_image(om.maps[k], a) < a) return false;
    return true;
}

// The prefix test of the enumeration (pruning by prefix): can a vector that
// starts with these coordinates be the smallest of its orbit? A map whose image is already smaller than a at the
// first position where the two differ, with every position up to there fixed by the prefix, rules the whole prefix
// out. Exact for a full vector (then it is is_orbit_representative); for a proper prefix it never rejects a prefix
// of a representative, and may keep a prefix that has none.
struct PrefixTest {
    // inverse[k][p] = the coordinate whose value the k-th map puts at position p: image[p] = a[inverse[k][p]]
    std::vector<std::vector<int>> inverse;
    explicit PrefixTest(const OrbitMaps& om) {
        for (size_t k = 1; k < om.maps.size(); ++k) {
            std::vector<int> inv(om.maps[k].size());
            for (size_t i = 0; i < inv.size(); ++i) inv[static_cast<size_t>(om.maps[k][i])] = static_cast<int>(i);
            inverse.push_back(std::move(inv));
        }
    }
    bool trivial() const { return inverse.empty(); }
    template <class T>
    bool has_no_representative(const std::vector<T>& prefix) const {
        const size_t k = prefix.size();
        for (const auto& inv : inverse)
            for (size_t p = 0; p < k; ++p) {
                const size_t src = static_cast<size_t>(inv[p]);
                if (src >= k) break;  // the image at p is not fixed yet: this map decides nothing
                if (prefix[src] < prefix[p]) return true;
                if (prefix[p] < prefix[src]) break;  // the image is larger whatever follows
            }
        return false;
    }
};

template <class T>
struct Orbit {
    std::vector<T> representative;
    long size = 1;
};

template <class T>
Orbit<T> orbit_of(const OrbitMaps& om, const std::vector<T>& a) {
    std::set<std::vector<T>> images;
    images.insert(a);
    for (size_t k = 1; k < om.maps.size(); ++k) images.insert(orbit_image(om.maps[k], a));
    return {*images.begin(), static_cast<long>(images.size())};
}

}  // namespace voa::vvmf
