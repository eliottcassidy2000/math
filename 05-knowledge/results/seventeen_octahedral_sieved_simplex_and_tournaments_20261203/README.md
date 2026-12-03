# Seventeen: the first octahedral hole, two tournament cores, and a smaller seven-term threshold

**Threshold:** every integer \(N>\exp(9{,}030{,}020)\) is a sum of seven positive octahedral numbers. This lowers the [preceding divisor-simplex threshold](../pollock_seven_brady_divisor_simplex_20261203/) \(\exp(9{,}187{,}520)\), starting from [Brady's paper](https://arxiv.org/abs/1509.04316). The finite gap to Pollock's conjecture remains open. **Tournament classification:** there are exactly two strong cores with 17 directed Hamiltonian paths, both on six vertices. Every other example is one of these cores with transitive padding.

## 1. A budget simplex cut at height 17

The octahedral values begin \(1,6,19\). On the section \(x+6y=N<19\) of the lattice budget simplex \(x,y\ge0,\ x+y\le b\), the minimum number of summands is attained at the largest integer \(y=\lfloor N/6\rfloor\): it costs \(N-5\lfloor N/6\rfloor\). In consecutive length-six ranges this has maxima 5, then 6, then 7. The first height requiring seven is \(17=5\cdot1+2\cdot6\). This multiset is unique at the seven-term budget. The summands are not pairwise distinct; the distinct-only problem does not represent 17 at all. At height 17 a six-term witness would require \(y\ge3\) from its budget, and \(y\le2\) from its height. This is a lattice obstruction, not a continuous one: the axis intercept \(y=17/6\) is under budget.

## 2. Sieve the logarithmic simplex, rather than putting the primes back into the box

Use the same notation as the [previous proof](../pollock_seven_brady_divisor_simplex_20261203/). In Brady's Lemma 17 the two decisive harmonic sums are weighted by \(f_8(n)=2^{\omega(n)}d(n)^2\) and \(f_4(n)=d(n)^2\). Here \(d\) is the divisor-count function, and \(f_k\le d_k\), where \(d_k\) counts ordered \(k\)-factor tuples. The preceding proof replaced a box by a simplex but used \(d_k\) even at the small primes. Keep those local weights exact on \(P=2\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17\).

For \(u=\log X\ge0\), inclusion-exclusion gives
\[
 \sum_{\substack{n\le X\\(n,P)=1}}\frac1n\le \alpha u+\beta,\qquad
 \alpha=\prod_{p\mid P}(1-1/p),\quad
 \beta=\prod_{p\mid P}(1+1/p)\left(1+\sum_{p\mid P}\frac{\log p}{p+1}\right).
\]
To see the bound even when \(X\) is small, compare \(H_{\lfloor X/d\rfloor}\) to \(\log^+(X/d)\), with error at most 1, then compare the latter to \(\log X\), with error at most \(\log d\). Summing the absolute errors against \(1/d\) gives \(\beta\). The logarithmic measure of the *coprime* factors is now dominated in cumulative mass by \(\beta\delta_0+\alpha\,du\). Convolving \(k\) times and bounding as in the previous simplex proof gives the harmonic bound for \(d_k\) restricted to \((n,P)=1\):
\[
 \alpha^k(u+k\beta/\alpha)^k/k!.
\]

Write each integer uniquely as its \(P\)-smooth part times its part coprime to \(P\). For the smooth part sum its actual \(f_k\) weights with no cutoff, which can only increase the bound for the remaining factors. Thus the full harmonic sum of \(f_k\) is at most \(G_k(u+k\beta/\alpha)^k/k!\), where the local series give
\[
 G_4=\prod_{p\mid P}(1-1/p)^4 v_p<0.616,
 \qquad G_8=\prod_{p\mid P}(1-1/p)^8(2v_p-1)<0.01026,\qquad
 v_p=(1+1/p)/(1-1/p)^3.
\]
The exact replay confirms \(\beta/\alpha<49\). At the cutoff \(X=(4M/g)^{3/16}\) in Brady's proof this is absorbed by replacing the previous \(\log M+50\) by \(\log M+2200\). The multiplicative savings apply only to the corresponding harmonic factor in each estimate, and the third term is unchanged. Explicitly,
\[
 S\le M^{1/2-\tau+10^{-6}}\left(
 \frac{0.01026\,e^{73.35}(\log M+2200)^9}{8!}
 +\frac{0.616\,e^{76.34}(\log M+2200)^8}{4!}
 \right)+ e^{13667}(\log M+12)^6 M^{1/2-1/160}.
\]

With \(L_0=6{,}020{,}000,\ \tau=1/26493,\ \epsilon=1/6000000\), the old class-number prime product and tourist estimate still apply. In the previous note's notation the log of the tourist ratio is \(<-0.02\) at \(L_0\); the three log ratios for \(96S/(CM^{1/2-\epsilon})\) are \(<-0.31,-1.4,-10\). Their exponentials sum to less than one. Each ratio decreases beyond \(L_0\). Hence Brady's two-candidate ternary statement works at \(\exp(L_0)\). The preceding note's scale-and-port argument applies unchanged with the new \(L_0\) and gives the positive seven-term threshold \(\exp(3L_0/2+20)\).

The sieve limit 17 is operational here: at these fixed numerical parameters, stopping at 13 makes this chosen majorant exceed one; stopping at 17 certifies it below one. This is not an assertion that 17 is optimal after varying the parameters or proof. See [cutoff.py](cutoff.py), which uses exact rational bounds for every new numerical inequality and rechecks the scale and port conversions.

## 3. Tournaments are orientations of the simplex skeleton, not themselves simplicial complexes

Orient the edges of the simplex on \(n\) vertices. Project the orientation cube onto the score vector by sending every edge endpoint choice \(i\to j\) to \(e_i\); its image is the permutohedron \(\sum_{i<j}[e_i,e_j]\). A support functional \(w\) is maximized at the chosen score precisely when \(w_i\ge w_j\) for every chosen \(i\to j\). It must be constant on each strong component. Conversely one may choose weights strictly decreasing along the total order of strong components. Therefore the score's minimal face is the product of the component permutohedra. Its dimension is \(n-c\), where \(c\) counts strong components. Hamiltonian paths likewise concatenate independently across the ordered components, so their counts multiply. This proves an exact reduction from the large simplex to its nontrivial blocks.

The all-order census at 17 uses [Moon's strong deletion property](https://doi.org/10.4153/CMB-1966-038-7): every strong tournament of size \(n>3\) contains a strong subtournament of size \(n-1\). On adding any vertex, every old Hamiltonian path can be extended by a deterministic insertion, with distinct old paths recoverable by deletion, so counts cannot decrease. Grow only strong cores of count at most 17 from the directed triangle. Identify isomorphic states by encoding them along each directed Hamiltonian path and taking the lexicographically least code (the orbit of framed words is exactly the isomorphism test). The exact lists of retained path counts, with one entry per class, are:
 
| order | strong path counts at most 17 |
|---|---|
| 3 | 3 |
| 4 | 5 |
| 5 | 9, 9, 11, 13, 15, 15 |
| 6 | 15, 15, 17, 17 |
| 7 | none |

Prime factorization of 17 now forces a single strong core. Thus the \(n\)-vertex count of isomorphism classes with \(H=17\) is \(2(n-5)\) for \(n\ge6\), and zero below six. All these score vectors lie in five-dimensional faces, regardless of ambient order. All classes are rigid: a tournament automorphism fixing a path as an ordered list is the identity, so the automorphism group has order dividing 17; a six-vertex core cannot have order-17 automorphisms. Consequently the fixed-spine tiling fibre also has size 17.

The [Grinberg–Stanley cycle-pack formula](https://arxiv.org/abs/2307.05569) evaluates the face polynomial of the complex of disjoint directed odd cycles at 2 (the empty face counts once). The two cores both have four triangles; their remaining pack data differ:

| core (outgoing bit masks, labels 0 through 5) | pentagons | disjoint cycle pairs | face polynomial | one-flip predecessors of count 5 |
|---|---:|---:|---|---:|
| (2,4,9,19,39,15) | 2 | 1 | \(1+6z+z^2\) | 2 |
| (2,4,57,51,35,3) | 4 | 0 | \(1+8z\) | 0 |

Thus the same 17 can hide a one-dimensional pack face or no such face at all. The two cores are each self-converse, with a unique arc-reversing permutation, and each has five paths fixed by reflection with six reflected pairs. Padding preserves these data when the numbers of singleton blocks on the two sides agree; otherwise converse exchanges the two padding placements. In particular there are exactly two self-converse \(H=17\) classes at every even order at least 6 and none at odd order. This gives the two literal groupings \(17=5+2\cdot6=5+6\cdot2\): five ones plus two sixes in the octahedral sum, and five fixed points plus six pairs in the tournament. No canonical bijection of the pile decomposition with individual path positions is claimed.

For the [old physical 5-to-17 switch](../five_seven_twelve_seventeen_moore_splitting_20261203/), the 12 new paths split as **4 new reflection-fixed paths + 4 new partners of old paths + 4 paths in two entirely new reflected pairs**. The other strong core has no one-arc predecessor of count 5. These are exact distinctions from [tournaments.js](tournaments.js), rather than consequences of the scalar count alone.

## 4. Other repo occurrences of 17, and what actually transfers

- **Moore packets:** the [17-to-12 split](../five_seven_twelve_seventeen_moore_splitting_20261203/) removes five contacts across the sibling pentagon but preserves contrast \(17-10=12-5=7\). The split is in a 50-address quotient candidate, not a degree-57 graph. The nearby [Petersen unit-distance census](https://github.com/eliottcassidy2000/math/commit/9516c6e30898019a4c6dce04bedf16c2af1b6ece) singled out 17 and 19 among primes up to 37. Both statements depend on actual adjacency, unlike the mere equality \(17=12+5\).
- **Square sums and Pythagorean geometry:** the [square-sum replay](../square_sum_spectrum_overnight_20261030/) places 17 in the small exceptional path-size set \(\{1,15,16,17,23\}\) below the full tail at 25. The [reflection-orbit session](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) treats the window \(\{15,16,17\}\) using square targets \(9,16,25\); another [thread](https://github.com/eliottcassidy2000/math/commit/e4b3ddeb6b56425b54a98a6764e2afe886f6107c) treats \(8^2+15^2=17^2\). These are different roles for the integers, but both invite replacing a crude box by an actual constrained section. The square-sum session also gets exact rational Hankel rank 17 for two-feedback path-count controllers; that counts necessary linear continuation coordinates, not path witnesses.
- **Collatz:** the [free-versus-sporadic analysis](https://github.com/eliottcassidy2000/math/commit/79a2a464d944f3a5781d054629edf29a4887354a) distinguishes the negative cycle through \(-17\) from freely scalable cycle words. On the positive \(3x-1\) odd-only sheet its valuations are \((1,1,1,2,1,1,4)\), so the return compares \(2^{11}\) and \(3^7\), with defect 139. This is not the Fermat-polygon clock.
- **Fermat 17:** [prior polygon constructions](../fermat_polygon_chanpak_moore_20261129/) include the one-backward-arc family \(1+2^{n-2}\), giving 17 at \(n=6\); it is core B above. An order-17 *vertex-transitive* tournament is a different object: its automorphism group contains a 17-cycle, and each of the 8 directed step sizes gives 17 distinct paths. Its count is an odd multiple of 17, hence at least 153, not 17. In \(\mathbb F_{17}\), \(-1=4^2\), so quadratic residues themselves do not pick one direction from each opposite pair (they give a Paley graph, not a Paley tournament).
- **Tiling size versus fibre size:** the [size-17 blue-line experiment](https://github.com/eliottcassidy2000/math/commit/8d36acba2eea6e1b00eb88d84978e410f1532ad8) studies a different coordinate, the ambient vertex order. Numerical share statistics at that order should not be read as the structure of a 17-path fibre; the latter is classified above.
