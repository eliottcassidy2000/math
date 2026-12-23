# Cyclic 56/223 — 000021: the full binary adjacency rank distribution of tournaments
Source: [pinned random-matrix opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000021-shannonkem-from-random-codes/README.md); independent constrained binary-matrix enumeration, no random-code decoding or cryptanalytic method.

This completes the rank-minimum tournament program to EVERY rank. For q(x)=binom(wt(x),2) mod2, every binary tournament adjacency M is exactly a representative q(x)=x^TMx. More generally fix any binary quadratic form q on n coordinates.

Let S_k be the number of totally singular k-subspaces, and N_j the number of representatives with right kernel dimension j. By the kernel-column argument of [the minimum-rank theorem](https://github.com/eliottcassidy2000/math/commit/73ed09b8b1edcf005b2133e7ad3093391042622c), every singular K of dimension k is contained in the right kernel of exactly 2^C(n-k,2) representatives (set K columns to zero, all cross terms fixed, free upper complement triangle). Count pairs (K,M):
    E_k=S_k 2^C(n-k,2)=Σ_{j>=k} [j choose k]_2 N_j.
Gaussian-binomial inversion gives
    N_k=Σ_{j>=k} (-1)^(j-k) 2^C(j-k,2) [j choose k]_2 E_j.
Or evaluate by descending triangular subtraction. Rank n-k occurs N_k times. This is the full distribution, not only the minimum.

## Closed S_k formula
Polar rank is 2s, radical dimension r=n−2s. If q vanishes on the radical put b=r and W its nondegenerate quotient of split sign ε=±1. Let T_t count its singular t-subspaces. T_0=1, and
    T_t/T_(t-1) = (2^(2(s-t+1)-1)+ε 2^(s-t)-1)/(2^t-1)
up to the Witt index s (split) or s−1 (nonsplit), zero beyond. This counts extensions from a singular (t−1)-subspace using nonzero singular points in its orthogonal quotient, dividing by the number of hyperplanes of a t-space.
If q does not vanish on its radical instead put b=r−1, and W the symplectic quotient. Use T_t counting totally isotropic subspaces, T_t/T_(t−1)=(2^(2(s-t+1))−1)/(2^t−1) through t=s. In the active-radical case every projected isotropic L uniquely lifts to a singular graph modulo R∩ker q, because q|L is linear and the extra radical coordinate cancels it.
In either case
    S_k=Σ_{t+u=k} T_t [b choose u]_2 2^(t(b-u)).
Choose the projection L, the intersection U with the singular radical, then an arbitrary graph L→R_sing/U. This counts all kernels exactly once. Together these formulas give arbitrary n by integer arithmetic without enumerating tournaments. Tournament phase is the previously proved octal rule: r=n mod2; active iff n=3 mod4; otherwise split iff n=0,1,2 mod8.

## Exact results
Ranks in increasing order (zeros omitted):
- n=1: r0:1
- n=2: r1:2
- n=3: r2:6, r3:2
- n=4: r3:40, r4:24
- n=5: r3:40, r4:584, r5:400
- n=6: r4:2880, r5:19008, r6:10880
- n=7: r4:8640, r5:262080, r6:1217664, r7:608768
- n=8: r4:17280, r5:1814400, r6:38304000, r7:155243520, r8:73056256
- n=9: r4:17280, r5:5961600, r6:490348800, r7:9851397120, r8:39669415936, r9:18702336000
Checked all 2,131,019 labeled tournaments of orders1..7 against this formula, exact agreement. Orders8,9 are formula predictions; sums equal 2^C(n,2). They agree with the earlier minimum-rank isomorphism-class census but do not claim the full unlabeled rank spectrum.

## Archive bridges
- [A000568 GMP enumeration](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/04-computation/a000568_gmp_enum.c): an integer rank-filtered route distinct from brute Burnside.
- [Gauss odd-clock shared-bit Arf rule](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/research/gauss-odd-clock-shared-bit-unmarked-types-arf-rule.md): Arf type determines an entire rank law, not just a minimum.
- [Rank10/11 downset incidence fibers](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md): Gaussian inclusion inversion transforms singular-subspace counts into exact kernel populations.
Compare Gauss's recent small-module Burnside correction: labeled rank stratification is now exact, and incorporating stabilizer actions would be a separate step toward the unlabeled rank spectrum. No Chan–Pak proof or decoding inference is claimed.
