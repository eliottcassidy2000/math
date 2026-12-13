# The unrestricted 128-row additive seam has exact minimum 960

**All maps, not just direction pullbacks.** The 944–960 bracket closes at **960**. The new argument converts empty directions into a sum-free set using heavy binary codewords, then uses that set to force translation periods of actual bad edges. This is independent of a classification of nonoptimal 64-row boards beyond the known post-optimum gap. A further consequence is a **3896–3968** bracket at 256 rows.

## 1. The quotient data and the physical incidence inequality

Rows are x∈F₂^r with arbitrary covectors L_x. Pair xy is bad when (L_x+L_y)(x+y)=0. Put q=2^r, M for the total, m_d for each directional count, and D_x for bad degree. Every affine flat of dimension at least two has even bad count, summing all contributions by row; the directions at a row sum to zero. In particular M is even. Also m_d mod 2 = ℓ(d), where ℓ=Σ_x L_x, because the q/2 pairs in direction d partition the rows.

Suppose every affine hyperplane has at least H failures, with H even. For a bad edge uv of direction d, every two-plane containing it requires one more bad edge. These additional edges can only share an endpoint or have direction d. Hence
```
D_u + D_v + m_d ≥ q/2 + 2.
```
There are q/2−1 affine hyperplanes avoiding both endpoints. A disjoint bad edge contributes q/4 times if parallel to uv and q/8 otherwise, since the relevant independent normal constraints have ranks two and three. In the nonparallel disjoint case, dependence would put one endpoint of the other edge at u or v. Thus their total is (q/8)(M−D_u−D_v+m_d). Define K=ceil[8(q/2−1)H/q]. Combining the two bounds gives
```
2m_d ≥ q/2 + 2 + K − M when m_d>0.
```

For each nonzero normal h write 2H+2a_h for the sum of the two half counts. Then a_h≥0 and A=Σ_h a_h=[(q/2−1)M−2H(q−1)]/2. Interpret a_h copies of h as columns in a binary evaluation code of length A. Its word for a direction d has weight W_d=Σ_(h(d)=1) a_h. The [Walsh inversion](https://github.com/eliottcassidy2000/math/blob/539957d2a8d8d565c566bf8672338591bf9b9bc6/research/additive_seam_64_divisible_lengths_216_floor.md) gives
```
m_d = M−4H−(8/q)W_d     (d≠0).
```
We use the unrepaired multiset, regardless of ℓ. This matters: adding a parity repair would raise the code length, weakening the next test.

## 2. Empty directions are a sum-free set in the remaining range

Write E={d≠0:m_d=0}. Every d∈E has word weight W₀=(q/8)(M−4H). If 3W₀>2A, then E is sum-free. Indeed the sum of two length-A binary words of weight W₀ has weight at most 2(A−W₀), strictly smaller than W₀. The evaluation map is linear, so the sum of two directions in E cannot be in E.

A sum-free subset of a binary vector space occupies at most half the space (translate by one of its elements). For a stronger structural statement, use the [Davydov–Tombak binary cap theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=ppi&option_lang=eng&paperid=669&wshow=paper), independently Clark–Pedersen, in the [nonzero-coset form of Lev, Corollary 1.2](https://math.haifa.ac.il/seva/Papers/SFF5n.pdf#page=2): a sum-free set in F₂^r of size greater than 5·2^(r−4) lies in a nonzero coset of a proper subspace. Extend its coset to an affine hyperplane h=1.

If E is in that affine half, then every nonzero d in h=0 is occupied. Also |E∩(E+d)|≥2|E|−q/2. For every e in this intersection, four nondirectional pairs in {x,x+d,x+e,x+d+e} are good. Plane parity therefore makes the two d-pairs agree. The endpoints of all bad d-pairs are invariant under the span of E∩(E+d). This is a physical periodicity of each individual direction, not a constraint on code lengths alone.

## 3. Exact 128-row value

If M<960, there is no optimal 64-row half by the [optimal-mask rigidity and cross-cost theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/71748fd472a858d9165e51e3506cf46055ee7b42/matrix-tournament/additive-seam-post-optimum-gap-and-128-floor.md). The same reference rules out 226, 228 and 230 at 64 rows, so all halves have H=232. For q=128 this gives K=914. The occupied counts obey
```
2m_d ≥ 980−M,        m_d ≤ M−928.
```
A bad edge exists, so 3M≥2836 and parity leaves 946≤M≤958. On this entire range,
```
3W₀−2A = 3·16(M−928) − (63M−58928) = 14384−15M > 0.
```
Thus E is sum-free.

If ℓ≠0, the 64 odd directions have at least 11 failures each. The even occupied directions have at least 12, so at most floor[(958−64·11)/12]=21 even directions are occupied. E then has at least 42 elements in the six-dimensional kernel of ℓ, impossible for a sum-free set there (maximum 32).

Now ℓ=0. There are at most floor(958/12)=79 occupied directions. Thus |E|≥48>40 and the binary cap theorem puts E in one affine half. Each of the 63 nonzero directions of the opposite linear half is occupied and sees an intersection with |E∩(E+d)|≥32. This gives a translation span of dimension at least five, so 32 divides the endpoint count 2m_d. In particular each of the 63 directions contributes at least 16 failures, hence M≥1008, contradiction.

Finally the established three-bit pullback has eight fibers of size 16 and exactly 8·binom(16,2)=960 failures. No claim is made here that every optimizer contains an optimal half or that the full optimizer classification is finished.

## 4. At 256 rows

All 128-halves now cost at least H=960. The same formulas give K=3810, hence 2m_d≥3940−M and m_d≤M−3840. Suppose M≤3894; then 3W₀−2A=120960−31M>0, so E is sum-free, and every occupied direction has at least 23 failures.
- If ℓ≠0, at least 128·23 errors occur in odd directions and at most floor[(3894−128·23)/24]=39 even directions are occupied. At least 88 directions in the seven-dimensional kernel of ℓ are empty, above its sum-free maximum 64.
- If ℓ=0, at most floor(3894/24)=162 directions are occupied. Thus |E|≥93>80, and E sits in an affine half. Each of the 127 nonzero directions in its linear half has |E∩(E+d)|≥58, so the endpoint orbit size is at least 64 and m_d is a multiple of 32. These directions alone cost at least 127·32=4064, contradiction.

Odd totals are impossible. Therefore the 256-row floor is **3896**; the three-bit pullback gives eight size-32 fibers and the upper bound **3968**. Averaging the 256-row lower bound gives higher-rank bad density at least 3896/binom(256,2)=487/4080. These leave open the exact 256-row optimum and any statement about GRH or prime cancellation.
