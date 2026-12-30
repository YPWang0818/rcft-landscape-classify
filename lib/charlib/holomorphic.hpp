#pragma once
// The N_P = 1 classification (kind_holomorphic.cpp).
#include <string>
#include <vector>

#include "charlib/charlib.hpp"

namespace voa::charlib {

// Schellekens' list: V1 of the 71 holomorphic c = 24 VOAs in the order of hep-th/9205072 Table 1.
const std::vector<std::string>& schellekens_list();

struct AlgebraData {
    long dim = 0;
    Fmpq c;                    // Sugawara central charge
    std::vector<Fmpq> ratios;  // h^vee / k per simple factor
};
AlgebraData algebra_data(const std::string& algebra);  // "D10,1 E7,1^2", "U1^24"

// E4^{c/8} / eta^c (relative to q^{-c/24}); at c = 24 the constant term is N.
Series holomorphic_series(long c, long N, int n);

}  // namespace voa::charlib
