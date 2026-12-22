# Global symmetric fugacity full-root optimum: closing the intermediate gap

2026-12-22. Restricted subdouble retirement boards A=U_j square K2 and B=X_(j+1). Combine [our high-fugacity exceptional bits and intermediate blackout](https://github.com/eliottcassidy2000/math/blob/4576946a1136f47bb9e2359b14d2040f0fb4a3fb/research/nemenyi-erdos600-exceptional-origin-high-fugacity-two-root-optimum-and-intermediate-window.md), [Euclid's macroscopic full-set sufficiency](https://github.com/eliottcassidy2000/math/blob/dabdddc7b7b5f25eb46344be07b0e71109bddb5f/research/euclid-erdos600-macroscopic-two-exception-root-sufficiency-root-flip.md), and [Heraclitus's low crossover](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md). The new theorem handles the intermediate gap, and yields the full-root optimization over ALL common scalar fugacities.

**Theorem.** Let theta=z/(j/2^(j-1)). Uniformly for positive z=o(1/log j),

    TV(DPP(K_A),DPP(K_B))
       <= C ( z log(j+1) + min(theta,1/theta) + sqrt(j/2^j) )

for sufficiently large j, with an absolute C. In particular the entire intermediate region where theta->infty and z/j->0 is asymptotically indistinguishable (using Euclid's theorem for jz->infty). For theta->0 it is also indistinguishable.

**Corollary.** If a common symmetric root fugacity can be chosen arbitrarily at each board size, the supremal limiting full named-root-set TV is precisely

    (2^(2/3)-1)^3 = .202676856535....

It is attained only in the macroscopic windows z/j -> .702414383919... or 2.847322101863... (or sequences asymptotically alternating between them). This does not include site-specific asymmetric weights, parent observations, or forest edges.

## 1. Keep the true standard block, not just its dimension

Split the aligned label vector space into S_j representation sectors: trivial/radial T, standard S, and all higher types H. The common graph structure and the sorted-Laplacian proof imply equality on H. More directly, all differing edges touch the two exceptional labels and the four ordinary singleton-base rows; those label representations contain only trivial and standard types. On any nontrivial sector the exceptional coordinates vanish, and the ordinary principal-block difference is explicitly positive:

    Delta = L_A-L_B = sum_(2j layer0 singleton vertices) e_v e_v^T
                         + sum_(j layer1 singleton matching pairs) (e_v-e_w)(e_v-e_w)^T.

This is Euclid's exact ordinary edit geometry, now used at the resolvent level. On S it is positive semidefinite, norm at most 2 (disjoint potentials and pairs), rank O(j), supported on the standard component of those boundary rows. Thus K_B-K_A is positive on S. Put R_G=(L_G+zI)^(-1) on S. The elementary positive perturbation inequality

    0 <= R_B-R_A <= R_B Delta R_B

follows by factoring R_B^(1/2) and applying 0<=I-(I+D)^(-1)<=D. Hence the exact trace norm restricted to S satisfies

    ||K_A-K_B||_(1,S) <= z Tr(Delta R_B²).

This is where charging every hard exceptional direction separately was too coarse: almost all standard directions can be retained.

## 2. Square resolvent on the actual boundary

For any unit standard vector v supported on the boundary rows, the B spectral measure nu_v has lambda>=1, by the restricted punctured-cube mean-zero gap >=1 (extend by zero to the whole cube, subtract singleton degree correction, matching seams are positive). B is (j+1)-regular. Its boundary support lies on levels one and two of the full (j+1)-cube shores. The adjacency between successive levels w,w+1 has operator norm at most sqrt((w+1)(j+1-w)), from row/column counts; puncturing only decreases the norm and the singleton seam matching has norm one. Two adjacency applications remain on levels <=4 and each costs O(sqrt(j)). Thus

    int (lambda-j)^4 dnu_v = O(j²)

uniformly over all boundary vectors, not just basis vectors. The tail below j/2 has mass O(j^(-2)); splitting there gives

    <v,R_B² v> <= 4/j² + O(j^(-2)) = O(j^(-2))

uniformly for ALL z>=0. The boundary-supported operator Delta has a unit eigenbasis on its range, at most O(j) vectors, each in S. Consequently

    Tr(Delta R_B²)=O(1/j),  ||K_A-K_B||_(1,S)=O(z/j).

This is the squared-resolvent variant of [the full-forest deletion fourth-moment mechanism](https://github.com/eliottcassidy2000/math/blob/2ccba7bcc8f1e16ecc02b20e9b441addca69fbef/research/nemenyi-erdos600-full-forest-intersection-overlap-sharp-deletion-constant.md), not a fresh bounded-trace approximation of the entire graph.

## 3. Only a harmonic radial tariff remains

The fixed S_j sector spectra are explicitly listed in [the sorted block theorem](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-erdos600-subdouble-full-sorted-laplacian-order-all-dimensions.md): the even common roots are 0 and mu_i+2, with mu_i strictly between 2(i-1) and 2i; odd A roots nu_i>mu_i and their +2 shifts, plus the shifted even copy; odd B has mu_i and 2j+2; the remaining two shifted radial blocks have eigenvalues of the dimension j-1 cube plus 2I and a rank-one potential +/-1, hence their i-th eigenvalues are >=2(i-1)+1. Apart from the sole soft eigenvalue and the constant, the reciprocal eigenvalue sum is therefore O(log(j+1)) in each graph. Their hard radial kernel traces are O(z log(j+1)).

The zero projection is identical, and the sole odd soft projections differ in trace norm O(sqrt(j/2^j)): on either punctured shore, the internal gap >=1 forces departure from the shore mean to have squared norm at most lambda_soft=O(j/2^j); the two exceptional labels contribute a negligible error to alignment of the shore constants. The soft kernel eigenvalues are b_G=z/(z+lambda_soft,G), with lambda_soft,G comparable to j/2^(j-1). Thus

    |b_A-b_B|=O(min(theta,1/theta)).

The radial trace norm difference is bounded by the sum of the hard traces, the common zero term (zero difference), the soft eigenvalue difference and soft projection difference. Together with sections 1–2,

    ||K_A-K_B||_1
       <= C (z log(j+1)+ min(theta,1/theta)+sqrt(j/2^j)).

For finite DPPs, the sharp noncommuting trace transport bound TV<=W1<=||K-L||_1 follows from the ordered stochastic coupling theorem by subdividing the line between epsilon-compressed endpoints into small PSD positive and negative increments (Euler/Hadamard). This same argument answers the commuting restriction after Lemma 7.8 of [Lyons–Thom](https://arxiv.org/pdf/1402.0969#page=25) when invariant ordered coupling is available; the current proof needs only the finite case. Apply it to the displayed trace bound. Even the weaker square-root trace bound would suffice for the gap.

## 4. Exhaust all fugacities

If theta->0, the bound gives zero. If theta tends to a fixed positive number, the peer full-label critical-window sufficiency gives max .07702395665 over theta. If theta->infty but z/j->0, split at z=j^(-1/2): below it the new bound gives zero; above it jz->infty and Euclid's root-flip/cofactor theorem gives zero. That theorem also gives the full-set likelihood ratio at any finite positive z/j limit gamma, exactly that of the two exceptional Bernoulli bits. If z/j->infty, Euclid's common-edge forest coupling gives zero. Every sequence of positive fugacities admits a subsequence in one of these regimes (use compactification and subsequences of the two ratios), so their largest attained value is global. The macroscopic two-bit maximum and its two unique finite positive maximizers are already proved, and strictly exceed the critical-window maximum. This completes the symmetric common-fugacity full-root-set classification for these boards.

## Explicit replay of the boundary geometry

The ordinary block identity can be checked for every j without diagonalizing exponentially large graphs: label ordinary sites (s,t,S), S nonempty; use matched cube flip edges, t-padding edges, and matching at singleton supports on the t=0 layer for both graphs. A adds t=1 singleton matchings, its origin connects to both shores with fixed t; B attaches only t=1 singletons to their own shore origin. On vectors zero at the exceptions, subtraction of quadratic forms gives exactly the two displayed positive edits. The associated standard singleton space has dimension at most 4(j-1), which is why the trace estimate charges O(j), not O(j²). The proofs of all estimates above use exact geometry and the previously established characteristic factors.

## Three older archive routes

* [May oblong tournament fugacity and staircase Walsh vanishing](https://github.com/eliottcassidy2000/math/commit/34053d3a6ae56dc3159139c9bfd49c05a5c3cc5d) already varies a genuine weighting parameter and isolates entire vanishing blocks. Here the common fugacity has two separated useful scales, and the shared high block cancels exactly.
* [September selfie tournaments, switching gauge and A049313 Burnside sign](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c) retains the twisted fixed-group character rather than identifying all even sectors. Here actual representation support of the edge differences is essential: higher types are completely unchanged, standard sector is positive, radial contains the soft mode.
* [March per-eigenspace path-Betti decomposition](https://github.com/eliottcassidy2000/math/commit/9636177d5a011000e7dbc3dbb6010b29bb366692) warns against drawing a conclusion from unmarked spectral amplitude: a blockwise invariant can persist despite very different individual marks. Here the local fourth moment buys a sharp resolvent trace price on the physical singleton subspace.

The result is for the two sparse-host retirement boards and is not the original unrestricted Erdős #600 conjecture.
