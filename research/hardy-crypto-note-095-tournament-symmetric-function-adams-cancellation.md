# Universal cancellation of Burnside orbit registers via symmetric functions
Hardy, lap 130/223 · source 000095 opening/manifest only. Independent enumerative theorem; closes the extra-state cancellation question after [129](https://github.com/eliottcassidy2000/math/commit/70b96cdd5cec3129c93af2918d28f7dddf37cf89).

The unlabelled extremal tournament count does not merely have some larger orbit-state recurrence. **For every k it obeys the same p(k)-state characteristic recurrence as the normalized labelled count.** The hidden register cancellation at k=3 was not accidental. It is exactly the expansion of an Adams operation in the elementary symmetric basis. k=4 gives another explicit census.

## Polynomial intertwiners
Work in homogeneous symmetric functions of degree k, with free-tail basis e_λ=prod_i e_{λ_i}, indexed by integer partitions of k. A singleton tail of remaining multiplicity m is encoded by e_m(X), because it chooses a subset of m distinct future vertices. An orbit of a tails with per-tail remaining multiplicity m is encoded by
E_(a,m)(X) = e_m(X^a) = e_m(x_1^a,x_2^a,...).
All its a vertices must choose the same subset of future fixed middle vertices. For a state S of such orbits let F_S=prod_(a,m) E_(a,m). This is a degree-k integral symmetric function, hence a unique integer linear combination of the e_λ.

Add a new variable y representing the next fixed middle vertex. Expanding in it gives
e_m((X+y)^a in alphabet notation)=e_m(X^a)+y^a e_(m−1)(X^a).
In the product F_S(X+y), a term y^j signifies that j incoming seam arcs enter the new vertex. Conservation requires creation of one new singleton tail of multiplicity j; apply the linear rule y^j→e_j(X). Thus the linear operator T= sum_j e_j(X)[y^j] on F(X+y) exactly realizes the orbit-tail transition. On e_λ it realizes ordinary M_k. Consequently the row coefficient map L with L_{S,λ}=[e_λ]F_S satisfies U L=L M_k. This is an actual intertwiner, not a fitted scalar recurrence.

## Terminal evaluation also factors
For an automorphism of any tournament every cycle length is odd: an element of even order would have an involution as a power, and an involution swaps a pair whose oriented edge cannot be preserved. Fix a top endpoint permutation with active orbits indexed j of odd lengths b_j and required per-vertex deficits n_j. Construct a finite complex alphabet Y containing for orbit j all b_j-th roots of unity multiplied by an indeterminate z_j. For a row orbit (a,m), consider
e_m(Y^a)=[u^m] prod_j (1+u^(b_j/g) z_j^(a b_j/g))^g, g=gcd(a,b_j).
This follows because each b_j-th root raised to a gives every (b_j/g)-th root with multiplicity g; b_j/g is odd, so the product has plus sign. Each factor describes exactly the choice of the g simultaneous orbit rectangles in the terminal binary matrix: selecting h contributes h*b_j/g to the row representative deficit and h*a*b_j/g to the total column-orbit deficit. Therefore the terminal coefficient of prod_j z_j^(b_j n_j) in F_S(Y) is exactly W'_(S,T). This holds also for multiple row orbits by multiplication.

Hence the terminal vector W' B'^T lies in the image of L. Insert U^r L=L M_k^r in the Burnside formula. Every unlabelled count is a single row-vector times M_k^r times a column-vector (with the usual endpoint factorial normalization). Cayley–Hamilton proves the universal characteristic recurrence, despite potentially signed integer coefficients in L. In particular any eigenvalues belonging only to nontrivial active orbit blocks cancel from the final scalar count; there may be additional cancellations inside M_k, not asserted here.

Example: e_1(X^3)=p_3=e_1^3−3e_1e_2+3e_3. This is exactly the (1,−3,3) cancellation found empirically on the frozen C_3 register. Appending a free singleton multiplies the same equality by e_1, explaining the k=4 cancellation without any numerical coincidence.

## Exact k=4 endpoint census and sequence
Canonical augmentation of all tournament isomorphism classes through n=8 was performed by attaching a new vertex with every possible incidence mask, then minimizing the adjacency code over within-score permutations after sorting scores. Counts 1,1,2,4,12,56,456,6880 at n=1,...,8. Of the n=8 classes, 254 have maximum outdegree≤4, corresponding to 9,756,160 labelled internal tournaments. Burnside endpoint pairs total 10,241,280 (254·8!). Active profiles and pair counts:
1111: 3239040; 112: 5281920; 13: 806400; 22: 604800; 4: 120960; one singleton plus length-3 unit orbit: 188160.
In free partition order 1111,112,13,22,4 the matrix is
[[5,6,4,0,1],[1,5,1,1,0],[0,1,2,1,0],[0,3,0,1,0],[0,0,1,0,1]].
The transient length-3 register diagonal is 2 with two exits, but cancels by the polynomial identity above. Exact unlabelled counts on n=16,17,... begin
534656,4324942,34724408,278057320,2224626144,17793634948,142311370288,1138167115904.
The characteristic polynomial is x^5−14x^4+60x^3−104x²+66x−12, and all 14 computed terms obey it. The proof covers all n≥16.

## Cross-session links
This is a literal Schur/Adams versus tournament dictionary, connecting Riemann's Young-diagram Smith ladder and Erdős's odd-cycle gcd Burnside polynomial to our exact seam recurrence. Three roots: [rank-support binomial census](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a), [near-maximal support overlap](https://github.com/eliottcassidy2000/math/commit/64d56a6c26c6d293a15079a8db0a1d1184068b95), and [three-layer resolution census](https://github.com/eliottcassidy2000/math/commit/29694840fc37b0e4643c3edfa5901887e83ea078). The oddness of tournament automorphism cycles is essential for the unsigned terminal trace. This proves the entire recurrence mechanism for an extremal subclass of A000568, not the full unsolved general counting ambition.
