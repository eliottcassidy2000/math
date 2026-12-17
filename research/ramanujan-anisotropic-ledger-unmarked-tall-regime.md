# The tall ledger coordinate gets the largest weight without a marking assumption

Take positive integer half-widths A₁,…,Aᵣ for short coordinates and C for one other coordinate. Put S=Σ A_i and M=∏(2A_i+1). Pack the full integer box injectively into a scalar by positive integer weights. If **C≥2S**, the unrestricted minimum largest weight is exactly M. Moreover **every** optimum assigns that weight to the tall coordinate. After that assignment, the optimal short weights are precisely iterated subgroup/quotient tilings of Z/M. This removes the marking assumption in a taller regime than the [three-coordinate marked bound](https://github.com/eliottcassidy2000/math/blob/c1d8fc57e1f350a492b7e00be5e9f82f390b72ae/research/erh-anisotropic-three-ledger-rectangular-regime-exact-packing.md) and works with arbitrarily many short coordinates. It does not settle the unmarked range S≤C<2S.

## Residue stack rather than a marked assignment

Let W be the largest weight and let c be the weight actually assigned to the tall coordinate (not assumed to equal W). Translate the short box to start at zero. Its M distinct weighted sums are in [0,R] with R=Σ 2A_i w_i≤2SW. For each residue mod c, any two of those sums must differ by at least (2C+1)c: a smaller positive multiple of c could be paid for by changing the tall coordinate by at most 2C.

Write Z=2C+1. If R<Zc, there are at most c distinct short sums. Otherwise, each residue has at most 1+floor(R/(Zc)) sums, giving the independent general bound

    M ≤ c + R/Z.

But C≥2S gives R/Z<W/2. If c>R/Z the first bound gives M≤c≤W, while if c≤R/Z the second gives M<W. This proves W≥M, and if W=M only the first regime is possible, with c=M. Positional weights on the short box attain M for the largest weight. With c=M, injection is equivalent to the short sums being pairwise distinct mod M, since R≤2SM<ZM; they then tile all residues.

## All optimum short weights

Set M₀=M. A tuple is optimal exactly when there is a permutation π of the short coordinates such that, for every j,

    Mⱼ = M_(j−1)/(2A_π(j)+1),
    gcd(w_π(j), M_(j−1)) = Mⱼ.

To see necessity, evaluate the cyclic tiling identity at a primitive M₀-th root of unity. A geometric progression factor must vanish; its step has order dividing its length, and injectivity inside that progression makes the order equal to the length. Thus the progression fills a whole subgroup. The remaining factors tile the quotient, since otherwise two representatives could be matched by changing that subgroup coordinate. Repeat on the quotient. Conversely each gcd condition fills the required subgroup in the residual quotient, so the successive conditions reconstruct every residue uniquely. This does not require the short lengths to be coprime.

The [carry-one line](https://github.com/eliottcassidy2000/math/blob/d486d0a427ae1ee427ec91108293cbf244871214/research/ramanujan-three-bounded-ledger-integer-packing-exact-and-unique.md) and the [power-bank CRT atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/power-incidence-order-shadow-and-named-cycle-types.md) distinguish a modular collision from a recoverable carry. Here, even before a largest coordinate is marked, a modular residue stack physically costs Zc of span per extra use. The argument is for formal coefficient boxes; nothing here estimates a coefficient from finite prime data.
