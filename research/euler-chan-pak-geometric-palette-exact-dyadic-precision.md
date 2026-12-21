# Joint geometric palettes recover an exact number of dyadic bits

Take [Gauss's exact coefficient lattice](https://github.com/eliottcassidy2000/math/blob/f2285f4cf8e22e76143bbba6d3c2b768a0bb5a82/research/gauss-chan-pak-cover-polynomial-exact-coefficient-lattice.md). Let b be 1 or 2 according as n is odd or even, and d=(n-b)/2. Use r palettes k_j=3^j for 1≤j≤r. In the coefficient lattice, the sharp universal modulus for a linear recovery of H from these palette reads is

    2^(1+3r+v2(r!)), if d≥r+1.

Precision is modulo a power of two; the claim of optimality concerns universal linear readouts on the entire integral difference lattice. It does not assert a single tournament pair realizes the lower-bound lattice vector or obstructs arbitrary nonlinear decoding.

Write G_T(X)=(F_T(s)-s^n)/s^b with X=s². Thus G_T has even integral coefficients and degree ≤d−1. The read at k_j is normalized by subtracting k_j^n and dividing by k_j^b (an odd unit). Recover H as 1+G_T(1).

Let A(Z)=product_{i=0}^{r−1}(Z−9^i)=Σ_{j=0}^r a_j Z^j. Its constant a_0 is odd. If X^e is a monomial, the combination Σ_{j=0}^r a_j (9^j)^e gives A(9^e). It is zero for e<r. Otherwise its valuation is 3r+Σ_{i=0}^{r−1}v2(e−i), since v2(9^t−1)=3+v2(t) for positive t. The product of these r consecutive integers is r! times a binomial coefficient, so the valuation is at least 3r+v2(r!). As all coefficients of G_T are even, the explicit linear formula is therefore

    H ≡ 1 − a_0^(-1) Σ_{j=1}^r a_j (F_T(3^j)−3^(jn))/3^(jb)
        mod 2^(1+3r+v2(r!)).

For sharpness take the lattice difference 2 product_{j=1}^r(X−9^j), permitted if d≥r+1 by the complete lattice theorem. It vanishes exactly at every read and its value at 1 has valuation exactly 1+3r+v2(r!). No universal linear formula on these reads can add another bit. If d≤r, the same formula gives exact recovery over the rationals without modulus since every monomial has e<r.

For instance palettes 3 and 9 recover precisely eight lower bits in this sense, versus four from palette 3 alone. Palettes 3,9,27 recover eleven bits; adding 81 brings it to sixteen. The extra factorial is the precise carry contribution from consecutive exponent differences, not extra information assigned to any individual palette. This is a simultaneous congruence theorem, not Chan–Pak existence or a physical query bound.
