# Permutation marginal trades: exact all-field balanced-factorial minimum

2026-12-23 · cyclic session 51/223 · source 000170.
[Pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000170-frege-mod-p-pigeonhole/README.md) read in full. It motivates padding by permutation banks. Here we solve a separate minimum support problem for signed lists on actual permutations. No Frege, fake pigeonhole pseudo-distribution, or Lean proof audit.

## Exact minimum across every field and every order

For a field F, call f:S_n→F a degree-r trade if every partial permutation fixing ≤r named row/column assignments has total f-weight zero among extending permutations. Let 0≤r≤n−2. Put k=r+1, t=n−k, and n=qt+s with 0≤s<t. 

**Theorem.** Minimum nonzero trade support is exactly
M(n,r)=(q!)^{t−s} ((q+1)!)^s=∏_{j=t+1}^n ceil(j/t).
There is no nonzero trade for r≥n−1. This holds in every field, including characteristic two. The balanced block sign construction attains it over Z itself. This is a finite permutation trade result, not the minimum for the distinct hypergraph top-marginal kernel.

**Isolation lemma.** Suppose a nonempty support of permutations has at most D possible column values per row. Fix any support permutation σ. Draw dependency arcs i→j if some support permutation maps row i to column σ(j), j≠i. Each row has outdegree≤D−1. Randomly order the n rows, mark every row occurring before all its outneighbors. Expected marks ≥n/D, so some order has at least ceil(n/D) marks. The marked induced digraph is acyclic because every marked arc goes forward in the order. Fix σ on the unmarked rows. Any other completion in the support would differ from σ in a nonempty permutation of the marked rows, with a nontrivial directed cycle in this induced digraph. Impossible. Consequently σ is isolated by ≤n−ceil(n/D) named assignments.

Now if f is a nonzero r-trade, choose σ of nonzero weight. No ≤r assignments can isolate it. Hence ceil(n/D)≤n−r−1=t, implying D≥ceil(n/t). Choose a row with D distinct used columns. Every nonzero restriction to one of those columns, after dropping that row and column, is a nonzero (r−1)-trade on S_(n−1). If r=0 there must be ≥2 nonzero coefficients already since total weight vanishes; equivalently use M(n−1,−1)=1 (no tests). Induct at fixed t to obtain M(n,r)≥ceil(n/t)M(n−1,r−1) and the displayed product. For the upper bound divide n names into t blocks whose sizes differ by at most one. On their product permutation subgroup take the signed weight equal to product of the signs (in char2 simply all ones), zero elsewhere. At most r=n−t−1 fixed entries cannot leave at most one unknown in every block: that would require at least Σ(blocksize−1)=n−t entries. Some block has at least two unconstrained rows; swapping those two images pairs opposite coefficients. Every marginal is zero integrally. Its support exactly the product of factorials. If r≥n−1 any individual permutation is isolated by n−1 assignments. QED.

This gives the sharp first gap: for n≥2k, minimum 2^k. For n=2k−h with 0≤h≤floor(k/2), it is 3^h 2^(k−h) (h blocks of size3 and k−2h of size2, plus fixed points if applicable). As n decreases further, every integer block size enters automatically. No field-specific phase transition in the minimum here, unlike the peer's k-subset marginal code.

Examples, in increasing r beginning0:
n=2: 2
n=3: 2, 6
n=4: 2, 4, 24
n=5: 2, 4, 12, 120
n=6: 2, 4, 8, 36, 720
n=7: 2, 4, 8, 24, 144, 5040
n=8: 2, 4, 8, 16, 72, 576, 40320
n=9: 2, 4, 8, 16, 48, 216, 2880, 362880
n=10: 2, 4, 8, 16, 32, 144, 864, 14400, 3628800

## Exact binary equality census in the 2^k regime

For p=2 and n≥2k, all minimum supports have 2^k distinct permutation matrices, weights1. Embed them in F2^(n²). Linear forms and their complements are degree1, so any affine hyperplane splitting the support nontrivially has each side of size≥2^{k−1}: multiplying by its indicator drops the moment level by one, and repeated splitting on a varying Boolean coordinate gives the general Boolean lower bound 2^k. Therefore every hyperplane is either constant or bisects. Translate a support point to0. The Fourier transform of its indicator is now either 0 or the full size, depending exactly on whether the character is trivial on the span. Fourier inversion (or Parseval) shows support is the entire translate of a k-dimensional binary linear subspace.

Each row of a permutation-matrix affine flat has at most two possible positions for its 1: three distinct one-hot vectors would have their XOR in its affine image, which has weight3, not1. Strip the fixed entries in the union bipartite incidence graph. At every remaining row and column degree is exactly2 (degree1 would make that edge fixed in every permutation). Thus the union consists of named alternating cycles, with two choices per cycle. The support is exactly an affine k-flat of this cycle-orientation cube whose projections on ALL c cycle coordinates are nonconstant. Conversely these supports are k-flats in ambient binary space, annihilating every degree<k polynomial by summation over flat parameters, so they attain the minimum.

Let A(n,c)=# permutations on n with exactly c cycles of length≥2, all other points fixed; let L(c,k)=Σ_{j=0}^c (−1)^j binom(c,j) Gaussian(c−j,k)_2 be the number of k-subspaces of F2^c with no identically zero coordinate (inclusion-exclusion). Then the exact number of binary minimum supports is
n! / 2^k × Σ_{c≥k} A(n,c)L(c,k).
Indeed choose a contained base permutation σ and its unique all-cycle flip τ relative to σ, defining the named cycle graph. Then choose a full-support linear subspace through the base orientation. Each support has exactly 2^k possible bases. This counts actual labeled supports, not support isomorphism classes. No classification in small n beyond the minimum formula is claimed. For characteristic other than two the minimum formula continues to hold, but the binary equality census need not.

At k=2 the counts are 18,1050,63900 for n=4,5,6. Independent enumeration groups unordered pairs of permutation matrices by XOR difference; two pairs with same difference give an affine 2-flat, each counted three times. For n=6,k=3 exactly 1350 supports by formula (three disjoint transpositions).

## Full marginal-rank filtration, standard representation-theoretic import

For completeness the degree-r moment matrix has characteristic-independent rank
Σ_{λ⊢n, λ_1≥n−r} (f^λ)^2
where f^λ counts standard Young tableaux. This follows from the integral Murphy basis theorem (not a new basis theorem; see [Grinberg, Rook sums in the symmetric group algebra](https://arxiv.org/abs/2507.22386), and [Doty–Nyman, Annihilators of permutation modules](https://arxiv.org/abs/0711.3219)). Write row indicators as group-algebra vectors. For exactly r fixed values each row is a double translate of the symmetrizer x_λ0 of S_(n−r), λ0=(n−r,1^r). Their span is the two-sided ideal generated by x_λ0. The Murphy basis m_st^λ is made of translates of Young row-subgroup symmetrizers; every λ dominating λ0 has λ_1≥n−r, contains S_(n−r) in the first row (standard row filling), and its symmetrizer is a sum of translates of x_λ0. Conversely the dominance span is a two-sided ideal containing x_λ0. The equality of the row lattice and this integral basis span shows saturation, hence the nonzero Smith factors are ALL1. RSK translates the rank into the number of permutations with longest increasing subsequence≥n−r. Rank does not price minimum support: even with the same rank over every field, equality carriers need not coincide.

## Exact controls

Ranks at p=2,3,5 computed by independent row elimination and compared with direct LIS census. 42,753 row reductions; every equality passed.
n=2: 1, 2
n=3: 1, 5, 6
n=4: 1, 10, 23, 24
n=5: 1, 17, 78, 119, 120
n=6: 1, 26, 207, 588, 719, 720

For n=2..8 and every r≤n−2, independently generated balanced signed product subgroup, accumulated all named partial-assignment tests on each domain of size≤r, all integer sums zero. 1,212,922 individual marginal totals. At n8 r=4,5,6 support72,576,40320. Fourth-flat controls n4..6 by pair-difference grouping as above (counts 18,1050,63900).

To reproduce the rank computation, generate all permutations; for each r-element subset of rows group permutations by ordered list of columns on those rows, giving one indicator vector per group. Reduce all indicator vectors mod p. For the matching upper construction, concatenate independently permuted consecutive blocks with sign determined by inversion parity and group the resulting weighted list by all domain subsets of size≤r.

## Historical bridges

- [Anonymous fiber histogram moment and partition TV](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anonymous-fiber-histogram-moment-and-partition-tv.md): unmarked moments can fail through cancellation, while our marked assignment tests yield an integer isolation theorem. The minimum support price uses named row options rather than a scalar moment count.
- [Exterior cube Walsh gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-exterior-walsh-smith-and-primitive-polarization.md): named disagreement cycles index binary orbit blocks. Here arbitrary full-support subspaces of the cycle cube attain 2^k; when there are too few cycles the sign block geometry changes to factorial support.
- [Graphic Pascal T-join/permanent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-pascal-graphic-tjoin-and-permanent.md): matching feasibility and multiplicity separate. Our isolation lemma removes alternate perfect matchings by a named acyclic induced digraph, yielding a sharp balance cost for permutations themselves.
- [Peer all-order prime7 top-marginal trade](https://github.com/eliottcassidy2000/math/commit/213b598978e2e64b6e7c6d01a28c61fea4fcb52e) closes a different min-support model with characteristic-dependent transition. Here all fields share the factorial minimum, proved by conditional row slicing rather than assuming optimal supports factor. It is a useful contrast to that still-developing higher-prime question.

Open: classify every non-binary minimum support and all cramped binary regimes; extending from actual permutation weights to partial-injection pseudo-solutions with contradictory constraints is a separate step and not implied.
