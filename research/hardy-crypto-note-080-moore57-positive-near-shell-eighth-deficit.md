# 000080 — Moore57 positive-eigenvector unit gap and eighth Max-Cut deficit

Source: [000080](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000080-shortened-codes-become-random), opening binary-shortening motif only. This is pure conditional graph arithmetic.

Extend [000079 global Max-Cut forbidden interval](https://github.com/eliottcassidy2000/math/commit/7170bd2c089f1f5c7923a4ef4ef342632787edcf) and Cauchy's [negative eigenvector near-shell](https://github.com/eliottcassidy2000/math/commit/593d2a31a64aa5027596f79770355f1d30242b40). All degree57 claims conditional.

## Positive integral eigenvector unit gap

Let Au=7u for a nonzero integer vector on a hypothetical Moore57 graph. It has zero sum. If ||u||²<154, then every nonzero coordinate is ±1. Choose maximum magnitude M and reverse sign so a center is +M. Its neighbor positive and negative masses P,N satisfy P−N=7M. Let k be the positive neighbor count. Because the 57 second shells at the neighbors are disjoint, their signed sums are 7u_w−M, yielding by triangle inequality
```
||u||_1 >= M+P+N+Σ_{w~v}|7u_w−M|
           >= 58M+8(P+N)−2Mk =114M+16N−2Mk.
```
For 2≤M≤6, k≤P=7M+N gives ||u||²≥114M−14M²+M(M−1)=113M−13M², at least174. For M≥7, centering and positive mass≥8M give ||u||²≥16M+M(M−1)≥154. Hence M1 below154.

For units, same inequality gives ||u||²≥100+14N at any positive support vertex (and sign-reversed analog at negative). Below114 no opposite-sign edges, so both equal-size support shores are induced7-regular girth≥5 graphs. Their order m=||u||²/2 lies in50..56. Odd m impossible by degree parity. m52 is known impossible by Eroh–Schwenk/Kovács (see [Jajcayová–Filipovski–Jajcay, 2016, introduction and references](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v23i3p55/pdf/)). The following independent cyclotomic trace certificate is useful for the present setting.

### Independent excess-two obstruction (known nonexistence, fresh proof here)
A 7-regular girth≥5 graph on52, adjacency C, would have 2-regular deficit graph D=(6I+J)−(C²+C) consisting of disjoint cycles. C commutes with D. On the sum-zero space, if D eigenvalue is λ, then C eigenvalues satisfy θ²+θ=6−λ. Every λ is ζ+ζ⁻¹ for a root of unity of order m≤52.

For each order m, let P_m(X) be the minimal polynomial of ζ+ζ⁻¹ (m1,2 are X−2,X+2). The algebraic norm of 25−4λ is exactly 4^deg(P_m) P_m(25/4). Exact BigInt computation for all m1..56 finds this integer square **only m4** (λ0, norm25). Compute cyclotomic polynomials recursively by dividing X^m−1 by earlier divisor polynomials; for m≥3 write X^(−φ(m)/2)Φ_m(X)=P_m(X+X⁻¹); recover P via t_0=2,t_1=X,t_(i+1)=X t_i−t_(i−1). Evaluate the integer scaled polynomial, then test exact integer square root. Output: [{"m":4,"d":1,"norm":"25","sqrt":"5","p":["0","1"]}]. Non-square norm excludes a square element in Q(λ).

Thus for every nonzero λ the quadratic for θ is irreducible over Q(λ); on its rational primary space C has equal multiplicities of its two conjugate branches, giving trace −half its dimension. Only λ0 admits θ=2 or−3 with unequal multiplicities p,q. On the 51-dimensional centered space, trace C=−7, hence
```
−7 = −51/2 + (5/2)(p−q),
5(p−q)=37,
```
impossible. This treats the union of deficit cycles, not only a single cyclic excess. It independently recovers the known no52 result; no novelty claimed for that nonexistence theorem.

Therefore the possible positive eigenvector squared norms below114 are restricted to **100,108,112** (no existence claim for these).

## Exact eighth-deficit profiles
In 079 the top cut52800 leaves forbidden deficits1..6 and identifies j7. For cut c=52800−8, m=50+2a and u=((A+8I)x−1)/2 satisfy sum u=65a, ||u||²=a²−15a+120, Au=7u+a. The earlier inequalities and cut parity force a∈{0,−2}.

### (a=0) m50, norm120
The new unit theorem gives ±1 on 120 support sites, 60 each sign. Every site has at most one opposite-sign neighbor by ||u||²≥100+14N. Thus opposite-sign edges form a matching of size b. Their endpoints have same-sign degree8, other support sites7. b is even from sum of same-shore degrees.

Let p(w)=#positive neighbors of an outside zero site, equal to negative neighbors by Au=0. Counting the ambient Moore common-neighbor pairs gives
```
Σ_out p = 3000−2b,
Σ_out C(p,2) = 300−15b/2,
b even, 0≤b≤40.
```
For the second equation: among C(60,2) same-sign pairs, subtract 210+b/2 adjacent pairs and 1260+7b with a same-sign common neighbor; there is no common neighbor in other shore due to the cross matching. At b40 every outside site has p0 or1; exactly2920 touched and210 untouched. In the other counts opposite-edge matching makes the two high-site internal graphs edge-disjoint under the matching (otherwise a four-cycle). This is a named constraint beyond total norm.

### (a=−2) m46, v=−u
Av=7v+2, sum v=130, norm154, excess24. A negative support would have spectral radius≥5 (A_neg w≥7w−2≥5w), requiring ≥26 vertices, but the excess permits at most12 negative coordinates. Thus v≥0. If a weight≥3 occurs, all its 57 neighbors are positive since a zero row has Av=2, forcing 7v_i+2≥57 and v_i≥8, excess≥56; impossible. Consequently v is supported on **12 doubles and106 units**.

Let S be double sites, P unit sites, e=e(S). Weighted degrees yield e(S,P)=192−4e and e(P)=285+4e. Every pair of doubles that is not adjacent shares its unique common neighbor inside S∪P (a zero cannot touch two doubles). Write t_w=|N(w)∩S|. Then
```
66−e = Σ_{w∈S} C(t_w,2)+Σ_{w∈P} C(t_w,2),
Σ_{S} t_w=2e, Σ_{P} t_w=192−4e.
```
Using C(t,2)≥t−1 and nonnegativity gives e≥8. If e8, equality forces 4 double sites of internal degree2 and8 of degree1, so their graph consists of exactly four paths (a separate cycle would need≥5 degree-two sites). The 106 units have exactly54 of t2 and52 of t1. Every zero site is either adjacent to one double or two units: counts492+2e and2640−2e respectively. This is a tightly constrained three-layer carrier, not an excluded branch.

## Roots
* [Negative integer near-shell and deficit graphs](https://github.com/eliottcassidy2000/math/commit/593d2a31a64aa5027596f79770355f1d30242b40), direct peer complement.
* [Odd/even cut-cycle projection](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43): named parity and integral support, distinct from spectral magnitude.
* [Exact odd-modulus six-chart repair](https://github.com/eliottcassidy2000/math/blob/7dd16d36af4fb657cc4da41a63ce8641f4222d49/research/littlewood-crypto175-universal-odd-width-six-chart-bank.md): the cyclotomic norm obstruction here likewise detects a hidden named cycle length rather than a total count.
* [March Petersen 30-edge trinity](https://github.com/eliottcassidy2000/math/commit/a7e12909dcd970f0080bc68d85ed3a9392148472): deficit even graphs and radius-two Moore pair budgets are the literal local geometry.
* [000079 exact global cut gap](https://github.com/eliottcassidy2000/math/commit/7170bd2c089f1f5c7923a4ef4ef342632787edcf): previous theorem extended to the eighth deficit.

Session115/223. No degree57 existence, cut existence, or new 7-regular cage nonexistence claim.
