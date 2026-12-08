# The arithmetic perspective board: exact local interpolation and a Klein-four obstruction to one global minor

## What was public on December 8, 2026

I read Levent Alpöge's [statement archive](https://alpo.ge/statements_only.tar.gz), SHA-256 8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796. It has 41 Lean files, all ending in a statement with a sorry proof. Neither shtuk nor Stepanov appears in any Lean file. This is the target interface, not source for the reported proof or its new definition. The author's [original announcement](https://x.com/__alpoge__/status/2130080183470411888) mentions Stepanov and a candidate absolute shtuka. For the earlier program see [Alpöge's November note](https://alpo.ge/remark.pdf); for a distinct established research program on this terminology see [Scholze's ICM paper](https://www.math.uni-bonn.de/people/scholze/Rio.pdf).

The archive is not one theorem. Rational abc is an explicit height vs radical inequality. Number-field variants add the normalized log discriminant and discuss fixed degree, relative degree, and uniform first-order radical slope separately. Effective Roth gives an explicit log-denominator cutoff; the subspace statement quantifies over place-indexed independent frames and asks for a bounded-height annihilating form. Vojta quantifies over atlases, local Weil functions and their moduli, a truncated count, and a bounded-complexity exceptional locus. The Zilber–Pink file includes both pure and mixed statements and purported complexity bounds; Skolem asks for computability and a finite effective cutoff. ERH is about Dedekind zeta zeros; Artin holomorphy is an entire extension of nontrivial irreducible Euler products, a separate conclusion.

## One object that can be checked

Vertices are distinct primitive points P_i=(a_i:b_i) in P¹(Q); an edge keeps its oriented bracket [i,j]=a_i b_j−a_j b_i (with a fixed choice of primitive sign), its p-depth v_p([i,j]) for each place, and its archimedean size. At a prime the relation is a full nested reduction tree, not a single orientation. The tournament is a projection of this board, not a replacement for it. Two readings are essential: which pair is close, and at which prime and depth.

### Exact projective interpolation lemma

For a prime p and degree d, form the evaluation matrix E_ij=a_i^(d−j)b_i^j, 0≤j≤d. Starting from an empty list, choose the next point that minimizes the sum of bracket valuations against the points already chosen. Let w_i be the minimizing cost at step i, indexed from zero, through q=min(number of points,d+1). Then the p-adic Smith entries of E are p^w_0,...,p^w_(q−1). In particular, requiring all evaluations to vanish mod p^m has exact lattice index p^Σ(m−w_i)_+.

Proof. Use homogeneous Newton columns G_i(X,Y)=(∏_{j<i}[P_j,(X,Y)])u_i(X,Y)^(d−i), with a linear form u_i unit at P_i. Pad the point list by distinct projective points if needed to get d+1 columns. These columns form a basis mod p: in a putative nonzero relation take the first nonzero coefficient, factor the product of all earlier brackets, and evaluate at that pivot; all later columns vanish and the pivot is a unit. Hence they form a basis over Z_p. The evaluation matrix is lower triangular in its active columns. In each such column all entries below the pivot are divisible by the pivot, exactly by the greedy condition; use row subtraction to diagonalize. Unused columns vanish at the actual evaluation points. The greedy costs are nondecreasing, giving Smith form. This is an elementary homogeneous p-ordering calculation.

Equivalently, an edge depth is the number of nested residue cuts on which its endpoints remain together. The next pivot is the point with least accumulated overlap. Counts without arrangements fail: mod 5 the sets {0,5,10,1,2,3} and {0,5,1,6,2,7} have the same three depth-one edges and no deeper edges. But their Smith depths are (0,0,0,0,1,2) versus (0,0,0,1,1,1). At precision one their evaluation ranks are 4 versus 3. Exact minors checked the general formula in 80 finite random cases in addition to the proof.

### The user's three Klein cuts force an arithmetic failure of global frame selection

Use four vertices 000,011,101,110 and place the three bit cuts at 2,3,5. CRT representatives are 0,16,21,25. Each place individually has a unit 2×2 minor. Every two places share a unit minor. But no individual minor is a unit at all three: **each pair disagrees on exactly two bits**, hence has equal residues at the remaining prime. The six unsigned differences are 16,21,25,5,9,4. The global ideal of minors is nevertheless the unit ideal (21−5·4=1). Correctly gluing the perspectives may require a *combination* of minors, not choosing a universally good one.

This generalizes with exactly the familiar separations 2,4,8: label vertices by F₂^r and places by its nonzero binary linear characters. Put each character value into its own prime-power residue coordinate by CRT. Each place admits a unit pair. Each pair is separated at exactly 2^(r−1) places, and has a determinant divisible by every assigned prime power at the other 2^(r−1)−1 places. Local unit-minor assertions do not give a simultaneous individual witness even if the primes are arbitrarily deep. This is an explicit obstruction to an oft-tempting arithmetic Stepanov shortcut, not an obstruction to Stepanov itself.

## What would amount to a proof step

For a nonzero homogeneous F with integer coefficients and height B=max |coeff(F)|, the product formula gives, whenever F(P)≠0,
\[
\sum_{p\in S}v_p(F(P))\log p
\le \log|F(P)|\le \log(d+1)+\log B+d\log H(P).
\]
The local Smith profiles compute the exact index of *joint* uniform-precision constraints, by CRT. They do not by themselves beat the right-hand side. If the constraints already force the polynomial to vanish identically on the input configurations, this is not a Stepanov certificate. The missing estimate is a construction of small global sections with high weighted vanishing plus a nonvanishing/transversality certificate. The Vojta file's atlas and exceptional locus are useful clues to what needs to be tracked, not proof of that estimate.

On the ABC three-mark chart use a+b=c, x=a/c, boundaries 0,1,∞. Each bad prime attaches to one marked boundary with depth v_p(a), v_p(b), or v_p(c); the radical discards depth. The three corresponding congruence conditions on numerator/denominator cut out a lattice of index equal to the product of the three coprime depth moduli. Thus two distinct rational points sharing those conditions have bracket divisible by that product, and their real separation is bracket divided by the product of denominators. This is an exact arithmetic gap principle and explains why higher jet data matter. It gives repulsion between points, not a bound on the height of a lone point. In function-field Mason–Stothers a Wronskian lowers each local order by at most one and has a global degree bound; the same ordinary derivation on Q vanishes. The missing transfer cannot be supplied just by drawing the same three cuts.

## Spectral transport: what a fourth mark must remember

For finite Galois E/Q containing K,M, put L=KM, I=K∩M and V_J=C[Hom(J,E)]. In V_L, via pullback of functions, V_K∩V_M=V_I: a function fixed under the two right stabilizer actions is fixed under the generated group. Thus there is an actual G-representation W=V_L⊖(V_K+V_M) with
\[
[V_L]+[V_I]-[V_K]-[V_M]=[W].
\]
It gives precisely the four-reading Dedekind compositum zeta quotient as an Artin L-function in the half-plane of absolute convergence, including ramified Euler factors by exactness of finite-group inertia invariants over C. Likewise the two-field quotient is the complementary G-representation in a larger permutation module. This is standard representation theory used as a target reduction: the missing analytic step is entire continuation for the nontrivial pieces of W, not positivity of its dimension or a tournament path identity.

For the golden quintic use the two three-dimensional icosahedral representations of A₅, related by conjugating with an odd permutation of the five letters. The two order-five classes have the same sign, and the same degree-five permutations' cycle lengths, but the two three-dimensional rotation traces at one class are φ and −1/φ. Their Euler polynomials (1−T)(1−2cos(2π/5)T+T²) and (1−T)(1−2cos(4π/5)T+T²) differ. This is a finite certificate that determinant signs and splitting types alone do not carry the Artin phase. The structural commonality with the interpolation board is preservation of marked transition maps and of which local witnesses agree; not an identification of valuation jets with analytic zeros.

A credible next benchmark is to prove one height-cost and nonvanishing inequality for a shared patch on P¹\{0,1,∞}, at the archive's rational-abc slope, or on the already bounded one-variable Roth/subspace test. That would genuinely advance the arithmetic method. No proof of the reported headline results is claimed here.
