# Every fixed Collatz peak ratio has a uniform finite-state language entropy

Following the [exact lift count through K=27/4](https://github.com/eliottcassidy2000/math/commit/22814821d046a4e365ed1fc5ddaf765c1170d28a), we can remove the remaining restriction on K by a positive-block matrix argument. This gives an exact *computable language entropy* for every fixed K>3, with no assumption about arithmetic genericity of a parity schedule.

Keep L=ln(3/2), α=ln(9/8), W=ln(K/2)=mL+Δ, with m≥1 and 0≤Δ<L. Let r∈[0,L), r_j=r+jα mod L, b_j=1 if r_j+α≥L. The homogeneous available lifts at time j are
```
D_j={0,...,m−1} plus {m} exactly when r_j≤Δ.
```
Use half-open generic intervals instead at equality if desired; it changes at most two sites on any orbit. A transition i→j' is allowed iff j'−i≥b_j−2. Its actual shortcut block length is 1+(2−b_j+j'−i). This is the exact rotation-lift encoding, including blocks with zero odd steps.

Let N_n(r) be the number of allowed lift paths across n transitions (n+1 sites), with any allowed endpoints. Equivalently multiply the finite rectangular zero-one matrices for successive phase pairs and sum entries.

## 1. Positive blocks and near-additivity

For every initial and final allowed state of a window of m+1 transitions there is a legal connecting path. From its initial state i≤m, decrease by one at each step until reaching zero, then stay zero until the last step, and jump to the requested final state. Every intermediate decreased state lies in the permanently available set 0,...,m−1; the allowed inequality never forbids a decrease by one or any increase. There are at most (m+1)^m possible intermediate state sequences.

Consequently for any length n≥m+1, each terminal state has at least C^(-1)N_n(r) incoming paths, where C=(m+1)^(m+1). Factor off the last m+1 transitions: each earlier endpoint connects to each terminal by at least one and at most (m+1)^m paths. For n<m+1 the same bound holds because every endpoint can be reached from initial zero and N_n≤C. Hence for any n,k≥0,
```
C^(-1) N_n(r) N_k(r_n) ≤ N_(n+k)(r) ≤ N_n(r) N_k(r_n).
```
This is multiplication at the same named boundary state, not independent path counts. The constant depends only on K.

## 2. Uniform entropy limit and certified approximation

The function log N_q(r) is bounded and piecewise constant with finitely many discontinuities at phase pullbacks, for each q≥1. Its rotation averages along increments qα converge uniformly in r to its normalized circle integral (irrational rotation, since α/L is irrational). Iterating near-additivity over length-q blocks and treating a bounded remainder shows
```
(1/qL)∫_0^L log N_q(r)dr − log C/q
 ≤ liminf_(n→∞) (log N_n(r))/n
 ≤ limsup_(n→∞) (log N_n(r))/n
 ≤ (1/qL)∫_0^L log N_q(r)dr,
```
with uniform lower and upper limits. Since q can grow arbitrarily, the uniform limit exists and is independent of phase. Denote it S_K. The two outer bounds are a finite algorithm to approximate S_K to any additive error: take q>log C/error, partition r by the finitely many rotated seams and width thresholds, count paths with exact integer matrix products, and weight their logarithms by interval lengths. This is a rigorously converging entropy certificate, not a single empirical matrix growth exponent.

## 3. Same rate for actual affine prefixes

For J≈ln x, the actual affine log corrections cumulatively are O_K(J/x) nonnegative. Enlarge the nominal phase guards around 0 and Δ by this amount; by uniform equidistribution only o(J) sites hit them. Outside those sites the exact lift set and transition rule coincide with the homogeneous ones. At exceptional sites the actual lift integer lies in a fixed enlarged set, e.g. −1,...,m+1.

For each of O_K(J) initial phase cells cut at all translated guards, seams and thresholds, ignore edges incident to the exceptional sites. On each surviving consecutive good run the path count is the corresponding homogeneous matrix product count. Repeated near-additivity bounds the product of good-run counts by C^(O(number of exceptional sites+1)) times the homogeneous N_J(r), using the omitted connecting runs with counts at least one. The exceptional site choices contribute at most (m+3)^(o(J)); endpoints of cells can be counted separately. Thus actual macro words have at most exp((S_K+o(1))J) possibilities. The true physical shortcut length is (ln3/L)J+O_K(1). Distinct entrance integers of a nonrepeating pre-drop path cannot share a word of at least log₂(Kx/2+1) bits, so the physical duration bound is
```
T≤x^( S_K L/(ln3 ln2) + o(1)).
```
This holds for every fixed K>3, including beyond all finite run thresholds.

## 4. Sharp physical word rate, not seed-time lower bound

Fix r0=0, q0=0, and q_J=0. For J≥2(m+1) the count with these fixed endpoints is at least a fixed constant times N_J(0): factor the first and last m+1 transitions and use the same positive-block property. At most one noninitial phase equals Δ (and none equals 0); if necessary enforce the permanent state q=0 at that site. The two subwindows can again be connected to this specified intermediate state at a bounded cost, by factoring positive blocks away from the ends. If the exceptional site is within m+1 transitions of an end, its nearby path can be chosen all-zero at a bounded cost. Thus exp((S_K+o(1))J) lift sequences obey strict interior bands. Append a final even step from q_J=0, so the homogeneous height there is <3x/2, and it drops below x. Each finite parity word has an unbounded progression of positive integer seeds; for sufficiently large seed its affine corrections preserve all strict inequalities. Distinct lift paths give distinct words. This proves the sharp first-drop language entropy but does not promise small enough seeds for a matching duration exponent.

## 5. Explicit useful upper bound at larger K

Even without evaluating all matrix products, the wrap edges b_j=1 are disjoint (α<β=L−α). Suppose their departing and arriving numbers of lifts are a,b∈{m,m+1}. The number of forbidden pairs is (a−1)(a−2)/2: for departing index i≥2 there are i−1 smaller forbidden arrivals, all below b. Their cost in log count is
```
rho(a,b)=ln(1−(a−1)(a−2)/(2ab)).
```
Assume no exceptional guards, which change the rate by o(1). Set l_pp=max(Δ−β,0), l_mp=min(Δ,α)−l_pp, l_mm=α−min(Δ,α). These are lengths of wrap phase subsets with sizes (m+1,m+1),(m,m+1),(m,m), respectively. Then
```
S_K ≤ (1−Δ/L)ln m+(Δ/L)ln(m+1)
       +[l_pp rho(m+1,m+1)+l_mp rho(m,m+1)+l_mm rho(m,m)]/L.
```
The result is exact through 27/4 and upper only beyond. At K=16 it gives duration exponent ≤0.830496; K=24 ≤0.917910. In wide bands a separate universal histogram upper bound also applies: physical length log₂ x has odd frequency ln2/ln3+o(1), so the binary entropy at that frequency bounds the exponent irrespective of K. This may be intersected with the matrix bounds.

Archive bridge: the [half-open phase atlas](https://github.com/eliottcassidy2000/math/commit/38f0e80de5a773dac800bf90a7231f8cba23ec34) supplies the actual marked cells; the [rotation IFS phase model](https://github.com/eliottcassidy2000/math/commit/3171a2f1e1b6621576e07b032f5067fa39ea2f50) provides the common base rotation; the [named-boundary path-cover clock](https://github.com/eliottcassidy2000/math/commit/16878c89e2decdee92274c7a4c5ebc2bca6dfd0a) is a discrete counterpart where intermediate endpoint identities matter. Positive block gluing is what turns a family of local constraints into one uniform entropy rate. The theorem remains conditional on the physical peak and does not settle global Collatz.
