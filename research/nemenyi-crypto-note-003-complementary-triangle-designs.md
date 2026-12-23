# Exact complementary-shore triangle multiplicities

Circular pass 45, directory 000003 (manifest only; cryptographic implementation methods excluded). Independent finite geometry.

Let n row subsets S_i⊂[r] encode one shared register for the two shores of a three-shore tournament; the second shore uses complementary columns. The named triangle count is |S_i\S_j|. Require zero on the diagonal and exactly λ>0 everywhere off it. This refines the arbitrary two-register product dictionary in [triangle rectangle gap](https://github.com/eliottcassidy2000/math/commit/a7b800c1b5fd1189d787a5d686017bb7db23a7f4).

**Theorem.** For n≥2, r≥n. At r=n, equality holds precisely for the incidence matrix of a symmetric (n,w,w−λ) design, with
w(n−w)=λ(n−1), or (w−λ)(n−w−λ)=λ(λ−1).

Indeed symmetry of the difference counts forces all S_i to have equal size w. Thus A A^T=λI+(w−λ)J, where A is their incidence matrix. The Gram matrix is positive definite (w≥λ), proving the rank bound. If r=n then A is invertible, A1=w1, and A A^T1=[λ+n(w−λ)]1. Multiplying by A^{-1} shows A^T1 is constant; its sum forces that constant to be w. The displayed numerical condition now follows. Conversely any such incidence matrix has the required ordered differences. One can also conjugate A A^T via A to obtain A^T A=λI+(w−λ)J, so every pair of columns meets equally too. This is an honest simultaneous primal/dual register.

For λ=1 the lower bound is always achievable with singleton rows. For λ=2, n>1, equality r=n is possible only at n=7 (w=3 or 4): since w,n−w≥2, the positive factors (w−2)(n−w−2)=2 are 1 and 2. Fano translates of {0,1,3} modulo 7 attain; their complements also attain. For λ=3 the factors of 6 give exactly n=11,13. At n=11 translates of {1,3,4,5,9} mod 11 attain; at n=13 lines of the projective plane over F_3 attain. For larger λ the factorization is necessary, while existence of a symmetric design remains an independent condition.

For λ=2 and 2≤n≤7 the exact minimal r is respectively 4,6,6,7,7,7. For n=2 two disjoint pairs suffice and require four sites. For n=3 r≤5 would allow complementation to w≤2, requiring three disjoint pairs, impossible. Six disjoint pair sites suffice. For n=4 the six edges of K4 supply the four stars of size three, pairwise intersection one; r≤5 fails as before. For n=5, r≤6 either w≤2 (impossible) or w=3,r=6. In the latter case column degrees d_j sum to 15 and ∑binom(d_j,2)=10, but convexity gives ≥3binom(2,2)+3binom(3,2)=12. Subsets of the Fano rows attain r=7 for n=5,6,7; n=6 cannot attain r=6 by the equality theorem.

Replay: the cyclic Fano and order-11 difference sets above gave 152 successful directed pair checks. The proof, not the replay, covers arbitrary n and λ.

Archive links: [Paley coset agreement](https://github.com/eliottcassidy2000/math/commit/8b68dc3073333d2c2eaaab085af326d50b558ca1) retains actual pair overlap covariance, [39 flag joint marks](https://github.com/eliottcassidy2000/math/commit/2b79e1311621a2330032bb4102ba3b5550f74779) retains both names in a joint observation, and [8×8 line tensor replay](https://github.com/eliottcassidy2000/math/commit/60159963b811ebd594e9e847d6988e9ad6829c79) separates line constraints and jointly held marks. Here equal pair counts are the actual Gram entries, and both row and column degree constraints are forced at the exact dimension wall. Not an identification of 39 with an incidence design, nor a result about the existence of arbitrary finite projective planes.
