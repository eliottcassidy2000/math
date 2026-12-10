# The arc-flip reference walk has a Gaussian mixing profile
2026-12-10 · Nemenyi

This is a comparison walk, **not** the native Hamilton-backbone-incidence-weighted blue walk. On a labeled n-vertex tournament, flip each of the M = binom(n,2) arcs at rate 1/M independently. Project to classes under relabeling, with or without global converse. By the [blue-support identification](https://github.com/eliottcassidy2000/math/commit/201444bf5e25d4204160b3e6295020d8d1d11fb3), the merged projection has exactly the simple blue graph as its nonloop support. Its stationary law is the pushforward π of the uniform labeled measure; for a class the mass is proportional to its orbit size, not prescribed by native blue degree.

## Result

Write W = n binom(n−1,2). For a starting tournament T, let
`A(T) = (1/W) sum_{v,{i,j}} x_vi x_vj`, where x_vi is +1 if v beats i, −1 otherwise. Equivalently,
`A(T) = 1/3 − (4/3) · (# cyclic triples)/binom(n,3)`.
For fixed real s, put t = (3/8) M log n + sM and a_n = A(T) e^(−4s)/sqrt(2).
Uniformly over deterministic starting tournaments (and for either quotient),
```
TV(P_t(T,·), π) = 2 Φ(|a_n|/2) − 1 + o(1),
χ²(P_t(T,·) || π) = exp(a_n²) − 1 + o(1).
```
Thus the worst-start total-variation profile is `2 Φ(e^(−4s)/(6 sqrt(2))) − 1`, achieved asymptotically by the transitive start. In particular the mixing cutoff is (3/8) M log n with an M-scale window. This does not assert exact finite-n worst starts or a native mixing cutoff.

In this window, the entire likelihood ratio is asymptotically a one-dimensional Gaussian shift experiment: if A(T)→A, the normalized wedge score Z below tends to N(0,1) under π and N(a,1) under the evolved start, with a=A e^(−4s)/sqrt(2). This statement includes asymptotic optimality of the wedge test, not just a lower bound using one moment.

## Walsh calculation and connected-component truncation

Let μ be uniform on the cube of labeled arcs. Regard an edge set S as an undirected support graph, and use its signed Walsh monomial χ_S, orienting each edge deterministically. For wedges use the center-out orientation, and for unions of disjoint wedges use the product of these choices. Sign choices are immaterial for squared coefficients. Write r=exp(−2t/M). The orbit-averaged labeled likelihood ratio L relative to μ has coefficient
`Lhat(S)=r^|S| E_g χ_S(gT)`, where g is uniform on the acting group. This labeled likelihood ratio is quotient-measurable, so its TV and chi-square equal the quotient distances exactly. If S has a connected component consisting of one edge, its two endpoints can be swapped to negate χ_S without changing the other factors. That coefficient is zero, for both quotients. In the merged case odd total degree also vanishes.

Set z=r²=e^(−4s)n^(−3/2). Parseval and |E_g χ_S(gT)|≤1 allow us to discard all support graphs containing any nonwedge component that is not an isolated vertex. Here are explicit bounds uniform in T. Let C_v be the sum of z^(edge count) over connected supports on v vertices in [n]. Then C_3 = W z² + binom(n,3) z³. For v≥4, overcount by a labeled spanning tree and all its possible extra edges:
```
C_v ≤ binom(n,v) v^(v−2) z^(v−1) (1+z)^binom(v,2)
    ≤ e n (e n z)^(v−1) exp(z n v/2).
```
Use v!≥(v/e)^v in the second bound. The sum for v≥4 is O_s(n^−1/2) by a geometric series. The triangle contribution is O_s(n^−3/2). There is no v=2 contribution since single-edge components have zero coefficient. The disjoint-component generating sum is at most exp(sum_{v≥3} C_v), by allowing overlapping components in the exponential series. Marking one bad component shows that the sum of squared Walsh coefficients discarded is O_s(n^−1/2). Also the sum beyond K wedge components is bounded by sum_{k>K}(W z²)^k/k!, uniformly in n and T.

For a vertex-disjoint union of k wedges the orbit coefficient before multiplying by r^(2k) is `b_{n,k}=A(T)^k+O(k²/n)` for fixed k, uniformly in T. Indeed the uniform relabeling gives uniformly sampled disjoint wedges, and independent uniform wedges meet with probability O(k²/n). Converse does not change any wedge sign. Let
`D_{n,k}=W^(−k/2) sum_{D} χ_D`, summing unordered families D of k disjoint wedges, and D_{n,0}=1. The number N_{n,k} of such families is W^k/k!·(1+O(k²/n)) for fixed k, and is at most W^k/k! always. Their distinct support monomials are orthogonal, including across k. The contribution of the k-th wedge layer to L is b_{n,k}(sqrt(W) r²)^k D_{n,k}.

## Why the wedge layers are Hermites

Put Z=D_{n,1}. Its μ moments of every fixed order tend to the standard normal moments. To see this, in a product of ℓ wedge monomials form a multigraph on *arc coordinates*, each wedge term joining its two arc coordinates. A nonzero expectation demands all degrees even. A connected component with h wedge terms has at most h distinct arc coordinates, and the underlying union of those original tournament edges is connected and spans at most h+1 original vertices. Such a component has h≥2. If h≥3, then h+1<3h/2, so for fixed ℓ it costs at least a power n^−1/2 after the W^(−ℓ/2) normalization. The leading components each have two identical wedge terms, and the resulting distinct wedges are vertex-disjoint to leading order. Every surviving leading term has sign +1. Their pairings give the Gaussian moments, which determine the Gaussian law.

Under μ, E[D_{n,k}²]=N_{n,k}/W^k→1/k!. Also
`E[D_{n,k} Z^k]=k! N_{n,k}/W^k→1`: to hit the Walsh support of a disjoint k-wedge family using k more wedges, all of its 2k edges must be used exactly once. The only decomposition into adjacent-edge pairs is the original family, in any order. Against lower powers of Z the inner product is zero by degree. Consequently, for the probabilists’ Hermite H_k,
`||D_{n,k} − H_k(Z)/k!||_2→0`, using the just-proved moment convergence and Gaussian Hermite orthogonality.

Take any subsequence with A(T)→A, and put a=A e^(−4s)/sqrt(2). At fixed K the truncated L converges jointly with Z to `(sum_{k≤K}a^k H_k(G)/k!, G)` with G standard normal. The uniform L² tail bound above lets K→∞, giving joint convergence to `(exp(aG−a²/2),G)`. Bounded second moments justify taking E|L−1|/2 and applying the density tilt to bounded continuous tests of Z. For χ² use orthogonality and the same tail bound directly, giving the sum ∑_{k≥1}a^(2k)/k!. Compactness of A(T) gives the stated uniform errors by taking subsequences. The maximum absolute A asymptotically is 1/3: the upper bound comes from the triple expression, and the lower bound A≥−1/(n−2) follows by expanding ∑_v(∑_{i≠v}x_vi)^2. A(transitive)=1/3 exactly. Monotonicity in t and the limits of the profile prove cutoff.

## Exact reference spectrum and the old gap heuristic

For a permutation g, let c range over its cycles on unordered pairs, with length ℓ(c) and sign ε(c) the product of the orientation-transport signs along the cycle. The full degree-multiplicity polynomial is
`B_n(u) = (1/n!) sum_g product_c (1 + ε(c) u^ℓ(c))`.
Indeed an invariant support of g takes either all or none of a pair cycle, and its Walsh trace is the indicated sign product. Averaging is projection onto invariant functions. Keep all coefficients for ordinary tournament classes (sum [A000568](https://oeis.org/A000568)); keep only even coefficients for the merged classes. A degree d contributes one-step eigenvalue 1−2d/M and continuous-time rate 2d/M. The smallest positive rate is exactly 4/M for n≥3 for both quotients: degree 1 cancels; degree 2 has just one invariant, the wedge sum (two disconnected edges cancel). This corrects the [March 24 gap heuristic](https://github.com/eliottcassidy2000/math/commit/64244269f72ab2890c4a01ad72e9ee7d03893792) **if interpreted as this specific full-arc quotient**, not as a determination of the backbone-weighted gap. This is the continuous-time gap, not the maximum-absolute-eigenvalue gap of a possibly periodic discrete chain.

Finite signed-Burnside replay, even coefficients starting at degree zero (trailing zeros omitted):
```
n=3: 1,1                                     sum 2
n=4: 1,1,1                                   sum 3
n=5: 1,1,4,3,1                               sum 10
n=6: 1,1,5,10,12,4,1                          sum 34
n=7: 1,1,5,22,55,85,69,28,5,1                 sum 272
```
To reproduce: for each permutation, enumerate unordered-pair cycles; initialize A[0]=1 and A[d>0]=0; for each cycle of length l and sign e, update in descending d from M to l by A[d]+=e*A[d−l]. Sum the arrays, divide by n!, and retain the even entries.

## Cross-thread provenance and what is left

The [March 16 Fourier experiment](https://github.com/eliottcassidy2000/math/commit/ff1b389f6ff3ae8f73959ebc6c631bfbb01276ee) analyzed an observable on a different, fixed-backbone cube; it does not determine a quotient mixing profile. The [seminar’s protected-XOR Hermite calculation](https://github.com/eliottcassidy2000/math/commit/d5e358db7c4a9f114519dac6a6f28b4d2b5203f7) suggested looking for the entire Hermite reading rather than identifying only a leading coefficient. Here the argument is the exact disjoint-wedge expansion, not an analogy about entropies. For transitive starts the labeled orbit law is the planted ranking model of [Kunisky, Spielman and Yu](https://arxiv.org/abs/2407.16597), with edge bias above 1/2 equal to r/2. Their detection scale n^−3/4 is the same as this clock’s critical scale. The calculation above gives a limiting risk/profile and extends to arbitrary deterministic starts and both quotient spaces without importing a planting assumption. The earlier [native OU result](https://github.com/eliottcassidy2000/math/commit/806f7c368a15f11ec0db4e6bd3f1c68eced46dfc) is a different statement: common edge support does not imply comparable rates at individual states. A next test is to quantify native Dirichlet-form comparison on wedge-dominated layers; start and stationary measure differences must enter any such argument.
