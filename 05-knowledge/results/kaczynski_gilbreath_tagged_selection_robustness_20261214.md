# Ordered and CRT-tagged robustness for Gilbreath selection languages

[Euler's path verifier](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502) certifies the winner mask on every selection in a take/skip language for a fixed list of slot locations. Its independent-coordinate margin applies before slot order can get in the way. Keep a prescribed separation and the slot tags together, instead: even with those extra constraints the exact worst-case comparison is a shortest path on a polynomial-size product graph. [Shannon's endpoint decks](https://github.com/eliottcassidy2000/math/blob/f47027120d176786dfa2069c4f866884911370bc/05-knowledge/results/shannon_gilbreath_sharp_one_spare_three_decks_20261214.md) give a second exact application: the tie tail puts precisely a Newton congruence on allowable tags.

## 1. An exact robust graph with order and fixed tags

Slots are numbered 0,…,P−1. In their supplied boxes [L_s,U_s], integer locations y_s must satisfy y_(s+1)−y_s≥τ and y_s≡r_s (mod Q), with integer τ≥1 and the same tag modulus Q≥1. The take/skip DAG has E edges, scans one slot at each step (silent edges can be retained separately), and records the number of previously selected slots. A fixed compiled comparison charges a_j y_s when slot s becomes selected rank j and nothing at skips. For ties run both minimum and maximum; for strict wins use the signed row and its minimum. These extrema will now include *all* allowed location assignments, not only the selections.

Write y_s=r_s+Q(z_s+c_s), with c_0=0 and

    c_(s+1)−c_s = ceil((τ+r_s−r_(s+1))/Q).

The separation constraints are exactly z_(s+1)≥z_s. The boxes give integer intervals

    ℓ_s = ceil((L_s−r_s)/Q)−c_s,
    u_s = floor((U_s−r_s)/Q)−c_s.

For any fixed selection, its linear objective achieves its extrema on monotone integer vectors using only values in the common finite set Λ={ℓ_s,u_s : all s}. Indeed the bounded real isotonic polytope has vertices at endpoint levels: if a maximal constant block hits none of its coordinate bounds, it can be moved in either direction a little while preserving all constraints, contradicting vertexhood. In particular these vertices are integer; a minimum over integer points therefore equals the real minimum.

Take the product with the last used level in Λ. For each next take or skip, choose a level in [ℓ_s,u_s] at least the previous one, and charge the compiled cost at the translated location y_s. An empty feasible path means the position boxes themselves do not allow a tagged separated list. Otherwise the same path computes the actual comparative minimum across all selections and locations. There are at most 2P levels. Use predecessor prefix minima in level order as each slot is processed; then the extra cost is only O(P E) per compiled row rather than quadratic in levels. Saved predecessors return a concrete selection and location list for a reported failure. As in Euler's verifier, if the compiled failure uses an incorrect earlier branch, replay identifies the first actual mismatch.

The identical proof works for real boxes and no tags by translating y_s=sτ+z_s and keeping real endpoints. For integer sup-radius boxes centered at given p_s, the existence of a failure is monotone in the radius. Thus any known upper bound for a reachable failure yields an exact radius by integer binary search. The real fixed-radius test does not need the restriction that the old disjoint neighborhoods have not yet touched.

**Example.** Take pool centers (0,10,20,31), require separation at least ten, and accept just the first, second and fourth slot. Right beats left by 11 initially. Independent locations would give margin 11/4, but under separation the exact real radius to failure is 5: the right gap is at least 20 (two separated slots), while the left gap is at most 10+2ε. The list (−5,15,25,35) realizes a tie. Keeping every location in its original residue class modulo 3 raises the integer radius to 6: below six the first two slots can move only three units each, and at six the list (−6,16,26,37) reverses the comparison. The exhaustive small example agrees with the endpoint graph.

## 2. Which tags lift a constant-row endpoint mask?

Take m+1 ordered points x_i (i=0,…,m), and the two m-point decks omitting opposite endpoints. Fix their proposed common row-constant mask with k strictly directed comparison rows followed by ties, 0≤k<m−2. For any radius-free integer realization, strict rows are fixed signs times ordinary signed differences. The first tie row for the gaps is the zero row at order k+1. Because the two shifted decks cover that entire row on the full gap tape, this is exactly

    Δ^(k+2) x_i = 0 at all available starts.

Thus a necessary condition for prescribed residues r_i mod Q is Δ^(k+2)r=0 mod Q. It is also sufficient for **every choice of signs** in the initial k rows. To see this, use the integral Newton expansion x_i=Σ_j a_j binom(i,j) with a_j=Δ^j x_0. The Pascal matrix and its inverse are integer and unit triangular, so the residue condition says precisely that all a_j for j≥k+2 vanish mod Q. Lift the first k+2 coefficients arbitrarily and set the rest to zero, giving an integer x^0 with the right tags and exact ties. Add a sufficiently large multiple of Q times Shannon's integer ordered realization of the selected strict rows and tie tail. It belongs to the same degree subspace and dominates all finitely many strict linear inequalities, including positive initial gaps. Tags and zero rows stay fixed. If k=m−2 there is no tie tail and there are no residue restrictions: choose any lift x^0 before scaling the strict realization.

Consequently a nonempty tie tail transports exactly k+2 free tag coordinates across the m+1 points; no hidden division by Q or by a factorial occurs. For prime Q>m, any k+2 marked positions are free by invertibility of the polynomial interpolation matrix, and the other residues are forced. With arbitrary Q one may always freely specify k+2 consecutive slots (translate the unit-triangular Newton chart); nonconsecutive free positions must be checked rather than inferred. Exact endpoint tags for a tied mask are therefore not independent CRT pins at all slots.

These are integer-position and comparison results. Neither one promises the resulting reduced classes are jointly hit by a real prime block, nor assumes those positions are prime. In particular the unresolved sieve task remains to hit a guarded language rather than just read a selected patch.
