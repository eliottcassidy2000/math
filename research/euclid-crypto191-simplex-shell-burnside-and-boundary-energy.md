# Higher simplex Ferrers shells: exact Burnside count and continuum boundary term (191)

Manifest only: 000191-matrix-mortality-undecidable, tree 81d72bd841b3b1b857d2c6416417a8c308816ae4. Independent combinatorial geometry. [190](https://github.com/eliottcassidy2000/math/commit/db2797eae440054212213b95931cfdf84f96b368) derived a weighted staircase law in two dimensions. Generalize to all simplex dimensions and classify the exact tied-shell symmetry by coordinate permutations, connecting the user's simplex/polygonal generators, hypergraph and tournament Burnside themes.

Fix dimension d>=2 and positive weights w_i. A finite downset of A cells in Z_(>=1)^d has cost sum_cells w·i. The cheapest A cells always form a downset with arbitrary subset of the final tied hyperplane. Let T(A) be the minimum. Then
  T(A)= [d/(d+1)](d! prod w_i)^(1/d) A^(1+1/d)
         +(sum w_i)A/2+O_w(A^(1-1/d)).
Proof: each selected cell is a unit cube in the positive orthant with mean cost w·i−sum(w)/2. The continuous optimum of volume A is the simplex w·x<=u, u=(d! prod(w) A)^(1/d), with integral d u A/(d+1). The selected cube union is trapped between two parallel simplices whose thresholds differ by sum w, since its largest selected tariff is a single threshold. Their volume discrepancy is O(u^(d-1)); subtract u before integrating equal-area symmetric differences to bound the excess by O(u^(d-1)). This proves the second term and all errors geometrically, in every dimension, without a Gauss circle discrepancy assumption.

## Equal weights: exact simplex shell
With w_i=1 and A=binom(L,d)+r, 0<=r<binom(L,d-1), full lower shells have sum of coordinates <=L, and the optional shell consists of positive compositions of L+1 into d coordinates. There are N=binom(L,d-1) such cells. Every r-subset gives a minimizing downset, with exact cost
   d binom(L+1,d+1)+r(L+1)
by summing s binom(s-1,d-1)=d binom(s,d). Hence the number of labeled minimizers is binom(N,r).

## Coordinate symmetry Burnside formula
Coordinate permutations S_d act on the optional shell. For permutation sigma and a divisor k of its order, the number F_sigma(k) of fixed optional cells under sigma^k equals
    [z^(L+1)] prod_(cycles C of sigma^k) z^|C|/(1-z^|C|).
Indeed every coordinate in a cycle must share one positive integer, and the shell sum is weighted by its cycle length. By Mobius inversion, the number of sigma-orbits of length l is
    n_l=(1/l)sum_(k|l) mu(l/k) F_sigma(k), l dividing ord(sigma).
An r-subset of shell cells is sigma-invariant exactly when it is a union of whole orbits. Burnside therefore gives the exact coordinate-isomorphism census
    (1/d!) sum_(sigma in S_d) [t^r] prod_(l|ord sigma)(1+t^l)^n_l.
This generalizes 189's self-transpose vs paired subset formula and captures genuine S_d symmetry, not just the number of cells. It is not the full tournament isomorphism group unless one separately proves that identification.

For fixed d>=2 and r/N tending to rho in (0,1), almost every optional r-subset has trivial coordinate stabilizer. A nonidentity permutation fixes only O_d(L^(d-2)) shell cells because its number of coordinate cycles is at most d-1, whereas N has order L^(d-1). Put z=r/(N-r)>0. The fixed-subset coefficient is bounded by z^-r prod (1+z^l)^n_l. For l>=2, (1+z^l)^(1/l)<=(1+z²)^(1/2)<1+z; for rho bounded away from endpoints the ratio is strictly bounded below one. Hence each nontrivial fixed count is exponentially small relative to binom(N,r) (whose saddle estimate differs from z^-r(1+z)^N only by a factor of order N^1/2). Thus orbit count is asymptotic to binom(N,r)/d!. The entire phase space is exponentially large while symmetric points are exponentially rare, despite exact computability of the Burnside formula.

Roots: [Sierpinski trivalent holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [CRT opposite-pair Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [27/125 affine octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md). Peer triple-fiber Burnside census integrates chirality flags and cycle-space holonomy; here actual coordinate cycles fix higher-simplex shells and arbitrary boundary subsets. This is a combinatorial model, not Pollock or a general A000568 formula.
