// A finite congruence count specific to F_33. Each prime-power divisor in
// the indicated range must survive the wheel and the squaring check.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using U = std::uint64_t;
bool hits_target(unsigned n, U q) {
#ifdef CHECK_FROM_TWO
    U x=2;
    for (unsigned j=0;j<n;++j) x=U((__uint128_t(x)*x)%q);
#else
    // The initial five steps are exact integers. On the small controls
    // reduce their result before continuing.
    U x=(U(1)<<32)%q;
    for (unsigned j=5;j<n;++j) x=U((__uint128_t(x)*x)%q);
#endif
    return x==q-1;
}
int main() {
    // Positive and negative controls, independent of the F_33 wheel.
    for (U i=1;i<=53000;++i) {
        U q=1+128*i;
        if (hits_target(5,q) != (4294967297ULL % q == 0))
            throw std::logic_error("F5 check");
    }
    constexpr U scale = U(1) << 35, m = U(1) << 27, bound = 7*m/4;
    constexpr U wheel = 3*5*7*11*13*17;
    static_assert(scale*bound+1 < (U(1)<<63));
    static std::array<bool, wheel> keep;
    for (U i=0;i<wheel;++i) {
        keep[i]=true;
        for (U p : {3,5,7,11,13,17})
            if ((1+scale*i)%p==0) keep[i]=false;
    }
    U candidates=0, hits=0;
    for (U t=1;t<=bound;++t) if (keep[t%wheel]) {
        ++candidates;
        const U q=1+scale*t;
        hits+=hits_target(33,q);
    }
    std::cout<<"t through "<<bound<<", wheel survivors "<<candidates
             <<", F33 congruence hits "<<hits<<'\n';
    if (hits!=0 || candidates!=84803961) throw std::logic_error("unexpected census");
}
