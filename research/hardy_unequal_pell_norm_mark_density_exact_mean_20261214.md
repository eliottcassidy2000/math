# Exact mean count of unequal-peak norm marks, with a cap constant

[Fermat's unequal-peak norm obstruction](https://github.com/eliottcassidy2000/math/blob/1f7393023357ebd2d606850eac1f502ce67a6527/research/fermat_gilbreath_unequal_ramp_norm_orbit_log_deficit_20261214.md) bounds near-optimal caps by O(D² log D). Here the relevant ideal count has an exact first main term, and an embedding interval of one Pell unit period realizes **every** counted ideal. This does not say their cap intervals are disjoint or that they satisfy the prime wheel.

Write h=|b−c|≥2, M=h²−2, and χ=χ₈. Every odd prime dividing M is split in Z[√2] since 2 is a nonzero square there. The prime 2, if present, has exponent one (h even gives h²−2≡2 mod4). Hence the number of ideals of norm M is exactly
```
A(h)=τ(M)/(1+1_(2 divides h)).
```
For H→∞,
```
Σ_(2≤h≤H) A(h) = 2 C H log H + O(H),
C = (2/3) L(1,χ₈)/ζ(2).
```

**Mean.** Pair divisors below √M with their complements; M is not a square, and √M lies between h−1 and h for h≥2. Each smaller divisor q then contributes the count of h≥q with h²≡2 mod q, weighted by 1 at odd h and 1/2 at even h. When q is odd the parity mean of each progression is 3/4; when q is even its surviving roots are even and the weight is 1/2. Write ρ(q) for the number of roots and w(q)=3/4 for q odd, 1/2 otherwise. Counting the h range gives (H−q)w(q)ρ(q)/q+O(ρ(q)), uniformly. The prime-power local factors give
```
Σ ρ(q)q^(−s) = ζ(s)L(s,χ₈)/ζ(2s).
```
At odd q the series is obtained by removing the 2-factor 1+2^(−s); even q are exactly twice odd q in the support. Thus the series for w(q)ρ(q) is the same odd series times 3/4+2^(−s)/2. Its residue at 1 is (1/(1+1/2))·(3/4+1/4)·L(1,χ₈)/ζ(2)= (2/3) L(1,χ₈)/ζ(2).

To justify the stated error, Dirichlet's hyperbola method gives Σ_{n≤Y}(1*χ)(n)=L(1,χ)Y+O(√Y). Convolve with μ supported on squares to obtain the corresponding ρ mean with O(√Y log Y) error, then remove its 2-factor or apply the same argument on odd integers. Partial summation yields Σ_{q≤H}w(q)ρ(q)/q=C log H+O(1); summing the divisor-pair count proves the formula with this C.

**No ideal is lost in one full unit band.** The ring Z[√2] is norm-Euclidean (round each rational coefficient in the basis 1,√2; the error's absolute norm is ≤1/2). Take each ideal of norm M and choose a generator of signed norm −M, multiplying by the norm −1 unit 1+√2 if necessary. Its positive real embedding has exactly one representative in [A,(3+2√2)A) under norm-preserving positive units. Here 3+2√2 is the smallest such unit >1: a positive one below it would be x+y√2 with integer y=0 or 1 and x²−2y²=1, giving only 1. If A≫H, the corresponding x,z are positive and x>h; parity x≡h mod2 follows from x²−2z²=2−h². Thus b=(x+h)/2 and c=(x−h)/2 are positive integral norm marks. Distinct ideals give distinct marks. This yields exactly 2 C H log H+O(H) marks (apart from the harmless h<2 terms) in a full embedding-unit band, not merely an upper bound.

**Cap bound with weight.** For B=2X, X∈[N,2N], deficit ≤D=o(N) requires h≤(D−4)/2 and X−b≤(D−2h−4)/4. For each h the positive embedding of a qualifying mark lies in a band of ratio 2+o(1)<3+2√2, so at most one mark per ideal qualifies. Weighting A(h) by (D−2h)/4+O(1), partial summation gives at most (C/8)D² log D+O(D²) such caps. This is an upper bound by multiplicity; the exact mark mean does not prove comparable distinct-cap coverage. No actual consecutive-prime occurrence follows.
