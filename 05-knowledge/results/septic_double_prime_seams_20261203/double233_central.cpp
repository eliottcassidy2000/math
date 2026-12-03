// Rigorous central-value enclosure for the 5-twisted Tate curve at t=466.
// double233_check.gp certifies the model, conductor, and the input bounds for r.
#include <pari/pari.h>

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
constexpr Int conductor = 107759697557550;
constexpr Int scale = 100000000000000000;
constexpr Int r_lower = 99999939472664646;
constexpr Int r_upper = 99999939472664647;
constexpr int terms = 50000000;

Wide floor_div(Wide x, Int divisor) {
    return x >= 0 ? x / divisor : -((-x + divisor - 1) / divisor);
}

Wide ceil_div(Wide x, Int divisor) {
    return -floor_div(-x, divisor);
}

Int upper_power(Int exponent) {
    Int result = scale, base = r_upper;
    while (exponent > 0) {
        if (exponent % 2) result = ceil_div(Wide(result) * base, scale);
        base = ceil_div(Wide(base) * base, scale);
        exponent /= 2;
    }
    return result;
}

int main() {
    pari_init(100000000, 2);
    GEN curve = gp_read_str(
        "ellinit([1,1,0,-1128605085592161571500,14593555628915912669243196450000])"
    );
    std::vector<int> factor(terms + 1), coefficient(terms + 1);
    for (int p = 2; p <= terms / p; ++p) {
        if (factor[p]) continue;
        for (int n = p*p; n <= terms; n += p) {
            if (!factor[n]) factor[n] = p;
        }
    }

    coefficient[1] = 1;
    Int weight_lower = scale, weight_upper = scale;
    Wide sum_lower = 0, sum_upper = 0;
    for (int n = 1; n <= terms; ++n) {
        if (n > 1) {
            const int p = factor[n];
            if (!p) {
                pari_sp checkpoint = avma;
                coefficient[n] = itos(ellap(curve, utoipos(n)));
                avma = checkpoint;
            } else {
                const int m = n/p;
                Int value = Int(coefficient[p]) * coefficient[m];
                if (m % p == 0 && conductor % p != 0)
                    value -= Int(p) * coefficient[m/p];
                if (std::abs(value) > 2LL*n) return EXIT_FAILURE;
                coefficient[n] = value;
            }
        }
        weight_lower = floor_div(Wide(weight_lower) * r_lower, scale);
        weight_upper = ceil_div(Wide(weight_upper) * r_upper, scale);
        const Wide twice = 2LL * coefficient[n];
        sum_lower += floor_div(twice * (twice >= 0 ? weight_lower : weight_upper), n);
        sum_upper += ceil_div(twice * (twice >= 0 ? weight_upper : weight_lower), n);
    }

    // Bound the absolute tail by 4*r^terms/(1-r). Compute the power by
    // squaring to keep the outward rounding small even when r^terms is tiny.
    const Int gap = scale - r_upper;
    const Wide tail_numerator = 4 * Wide(upper_power(terms)) * scale;
    const Wide lower_target = Wide(5745117) * (scale/1000000);
    const Wide upper_target = Wide(5745120) * (scale/1000000);
    if ((sum_lower - lower_target) * gap <= tail_numerator ||
        (upper_target - sum_upper) * gap <= tail_numerator) {
        std::cerr << "Central-value enclosure failed.\n";
        return EXIT_FAILURE;
    }
    std::cout << "Certified 5.745117 < L(A466,1) < 5.745120 using 50,000,000 coefficients.\n";
    pari_close();
}
