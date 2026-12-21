# Fixed-subgroup law: all Singer doubling spectra, including 3|m

In a centered planar difference set D⊂G with invariant automorphism T, let H=Fix(T). For each nonzero h∈H, its unique ordered difference d−e=h is fixed by T, hence T fixes each of d,e individually. Therefore D∩H is itself a planar difference set in H (possibly empty or singleton at trivial H). In particular
    |D∩H|(|D∩H|−1)=|H|−1.
For the even-order crown the centered D never contains zero (as proved in [the exact equivalence](https://github.com/eliottcassidy2000/math/blob/57f61dad641a31df35618c3b8b8a9df3ba940e57/research/gilbreath-odd-shore-crown-equivalence-planar-difference-set.md)), so if H is trivial the fixed-point count is zero. This argument applies to arbitrary finite abelian G and any multiplier power, not just the Singer field model.

## All cyclic orders q=2^m
Let N=2^{2m}+2^m+1, G=C_N, T:x↦2x. At time t, the size of Fix(T^t) is h=gcd(N,2^t−1). Write d=gcd(m,t), m=du,t=dv, gcd(u,v)=1, x=2^d. Since N|x^{3u}−1:
- If 3∤v, h divides x−1 and h=gcd(3,x−1). Thus h=3 when d is even, otherwise h=1.
- If 3|v, h divides x³−1. Because u≡±1 mod3, reducing N modulo x³−1 gives x²+x+1, which also divides x^{3u}−1 and x^v−1. Hence h=x²+x+1.

The exact fixed-point count F(t)=|D∩Fix(T^t)| therefore is
    2^d+1, if 3|(t/d);
    2, if 3∤(t/d) and d even;
    0, if 3∤(t/d) and d odd.
This is the full extension of [Euler's subfield law](https://github.com/eliottcassidy2000/math/blob/bf06d342455b3baf8bcb32cfbc950bc915681d13/research/gilbreath-singer-doubling-orbit-subfield-law.md), including the previously untreated 3|m case. It uses only uniqueness in the difference set, no choice of finite-field realization.

Since T^(3m) is identity, the number of d-cycles on the shore is determined by F on divisors of3m: recursively subtract all already computed shorter divisor contributions from F(d), then divide by d. For example:
- m=3, shore9: one9-cycle.
- m=6, shore65: one2-cycle, one9-cycle, three18-cycles.
- m=8, shore257: one2-cycle, one3-cycle, one12-cycle, ten24-cycles.
- m=9, shore513: nineteen27-cycles.

More importantly every cyclic planar difference set of order2^m necessarily has this same entire doubling spectrum, even if it were not Singer-equivalent. Thus this orbit statistic cannot by itself prove cyclic-plane uniqueness; it is an exact common quotient.

For noncyclic abelian G of type C_(n1)×…×C_(nr), the analogous fixed subgroup size is ∏_i gcd(n_i,2^t−1). A necessary condition is that all such sizes be h=s²−s+1 (and that the resulting fixed-point counts invert to nonnegative integer orbit multiplicities). This gives a direct elementary-divisor sieve for the existence and cyclicity problem, and a smaller planar difference-set problem inside every nontrivial fixed subgroup. The same marked sites must satisfy all such subplane comparisons.
