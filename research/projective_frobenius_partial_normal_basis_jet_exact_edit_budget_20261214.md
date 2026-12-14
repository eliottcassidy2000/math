# A partial normal-basis mark gives an exact intermediate edit cost

The [basis-blind prime-power carry](https://github.com/eliottcassidy2000/math/blob/18c9d7fb7fd801aec5840aa1c471de637b0da5ef/research/projective_frobenius_basis_blind_prime_power_walk_exact_carry_cost_20261214.md) and the [fully named minimax walk](https://github.com/eliottcassidy2000/math/blob/04ee94c4c080e512f483082bc2b3c2c8181d2a9a/research/projective_frobenius_coherent_minimax_bank_walk_20261214.md) are endpoints of a precise interpolation. Let \(D=p^a\), in characteristic \(p\), and fix a reference normal basis over \(\mathbb F_q\). Rather than fix the full basis or forget all of it, retain the generator modulo the first \(k\) powers of its nilpotent coordinate, \(1\le k\le D\), as defined below. For \(k\ge2\), all multiples of \(p\) up to \(q^D-q\) are attainable, and the exact full-walk minimax edit cost at successive \(p\)-point sizes is
\[
 \boxed{\,2q^{D-k}p^{\lceil\log_p k\rceil}-p\,}.
\]
Unlike an interpolation between endpoints by analogy, this gives the partial-frame stabilizer, its exact atoms, and an optimal nested-prefix rule.

## What the partial mark means and what it packages

The coordinate ring is \(R=\mathbb F_q[z]/(z^D-1)=\mathbb F_q[t]/t^D\) with \(t=z-1\). Normal-basis generators relative to the reference generator are indexed by \(R^\times\). Keeping its residue modulo \(t^k\) restricts allowed changes to the subgroup \(U_k=1+t^k R\). Require that the same acceptance rule give the same physical bank for all generators in that congruence class. Also require the bank itself to be Frobenius-invariant. Equivalently it is a union of orbits under \(\langle z\rangle U_k\), since \(z\) is the fixed Frobenius shift. This mark is a congruence of generator coordinates, not the first \(k\) entries of an arbitrary ordered basis.

A height-\(j\) vector \(v=t^{D-j} b\) with \(b\) a unit has \(U_k\)-orbit
\[
 v+t^{D-j+k}R
\]
(with the second term zero if \(k\ge j\)). This orbit has size \(q^{(j-k)_+}\). On the resulting classes of height \(j\), multiplication by \(z=1+t\) has exact period
\[
 p^{\lceil\log_p\min(k,j)\rceil},
\]
because the action on such a class is trivial first when \(z^s-1\) has \(t\)-valuation at least \(\min(k,j)\), and \(v_t(z^s-1)=p^{v_p(s)}\). Thus every atom at nonrational height \(j\ge2\) has the exact size
\[
 W_j=q^{(j-k)_+}p^{\lceil\log_p\min(k,j)\rceil},
 \qquad\text{with stock }\quad \frac{(q-1)q^{j-1}}{W_j}.
\]
Heights zero and one are rational and excluded. The quotient factor above is needed even when retaining a jet: changing a basis and moving along a Frobenius orbit are not the same equivalence.

## Exact walk at every prefix and compatible stride

The atom sizes form a divisibility chain. At \(k=1\) they are \(q^{j-1}\), with minimum unit \(q\). At \(k\ge2\) the minimum unit is \(p\), and before the first new atom of height \(j\) there are \(q^{j-1}-q\) sites in lower heights. For \(m=\min(k,j)\ge2\),
\[
 p^{\lceil\log_p m\rceil}\le p q^{m-2},\qquad W_j\le p q^{j-2}.
\]
The first inequality follows from \(p^{m-1}\ge m\) and \(q\ge p\). Consequently \(q^{j-1}-q\ge W_j-p\), proving the completeness condition for the named-block minimax theorem at every new denomination. For \(k=1\) the corresponding inequality is equality with unit \(q\). Equal denominations are combined, so only the first occurrence matters.

Let \(L\) be the smallest atom size whose cumulative stock reaches the target. The exact prefix cost on the finest grid of unit \(h\) (\(h=p\) for \(k\ge2\), \(h=q\) for \(k=1\)) is \(2L-h\). The [divisible-stride refinement](https://github.com/eliottcassidy2000/math/blob/9b24dfa38e0133e127743fb1f854046fa2759b9f/research/projective_frobenius_coherent_walk_all_divisible_strides_and_phases.md) applies to this same chain: on any stride \(H\) for which every denomination divides \(H\) or is a multiple of it, the same labeled selector attains \(\max(H,2L-H)\) on every phase and prefix. This concerns the jet-marked equivalence, not the more restrictive fully basis-blind rule for \(q>2\). For \(q=2\), \(U_1=R^\times\), so \(k=1\) is fully blind and \(k=D\) is fully named.

Over \(\mathbb F_{2^8}\) the exact full-walk costs for \(k=1,\ldots,8\) are
\[
 254,\ 254,\ 254,\ 126,\ 126,\ 62,\ 30,\ 14.
\]
The first two additional coefficients do not improve the cost at all: shrinking the unit orbit is offset by a newly visible Frobenius period. This is a concrete partial-frame effect that the comparison of just the two endpoints does not expose.

Three archive transfers: [the Collatz mod-27 marked rank clock](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/fermat_collatz27_moore_pythagorean_elliptic_binary_clock_20261212.md) keeps a branch period distinct from what a residue can see; the [arithmetic continuation map's integral jets](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/research_continuation_map_20261208.md) retain just a partial ordered comparison; the [definition-reconstruction ledger](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/absolute_reconstruction_20261209/README.md) emphasizes marking multiplicity without assuming a geometric descent theorem. The jet model above is finite and proves no arithmetic conjecture.

## Cumulative edits are a different objective, even with every prefix bound enforced

The [average named/blind separation](https://github.com/eliottcassidy2000/math/blob/29844f070e403a9dfcd4aab5ce7a36a306f91c2d/research/projective_frobenius_basis_blind_prime_power_walk_exact_carry_cost_20261214.md#the-average-cost-has-a-separation-too) motivates a distinction for intermediate jets. The canonical selector is minimax at **every prefix**, but at intermediate precisions it does not minimize total edits subject to those same optimal prefix bounds.

Its own total is cheap to compute exactly. At denomination \(W\) with smaller capacity \(S\), write \(C_-(x)\) for cumulative edits in the smaller selector through size \(x\), and let \(h\) be the unit. If \(x>S\), put \(j=\lceil(x-S)/W\rceil\). Then
\[
 C(x)=C_-(x-jW)+j\,[2W-h+C_-(S)-C_-(S-W+h)].
\]
Every copy of \(W\) contributes the same reset and an intervening tail of the old walk. Equivalently the bracket is the complete cost of a reset plus the repeated tail. Precompute these brackets in increasing denomination order, querying two smaller prefixes each time; thereafter any exact cumulative cost takes one downward pass. This is about the canonical selector and does not assume total optimality.

For the actual minimum at a finite stock, put one vertex at each feasible occupancy vector of each size (one coordinate per denomination). Between consecutive sizes retain a transition iff its cost \(\sum_i W_i|a_i-b_i|\) is at most the proved optimal prefix bound for the target. This cost is the true minimum for the two occupancies: keep \(\min(a_i,b_i)\) named blocks at each denomination. Such minimal-overlap choices can be made at every step successively without constraining the next transition, since no terminal block names are prescribed. A layered shortest path therefore gives the exact total optimum among all physically named walks meeting all prefix bounds. This is the minimization counterpart of the [surviving-block counting rule](https://github.com/eliottcassidy2000/abstract-structures/blob/d2498bc347a2890cb75b85a344f327cdc191ee20/cards/marked-ray-escape/coherent-bank-walk-counting.md).

For \(\mathbb F_{2^8}\) the complete finite result is:

| Jet \(k\) | Canonical total | Least total under all sharp prefix budgets |
|---|---:|---:|
| 1,2,3 | 1538 | 1538 |
| 4,5 | 1290 | 1082 |
| 6 | 1066 | 938 |
| 7 | 874 | 810 |
| 8 | 746 | 746 |

The difference starts early at \(k=4\). Here denominations \(2,4,8,16,32,64\) have stocks \(1,3,2,2,2,2\). Follow the canonical walk through size 30, where its cumulative cost is 74 and its occupancy is \((1,3,2,0,0,0)\). At sizes \(32,34,36,38,40\) use occupancies
\[
 (0,0,2,1,0,0),\ (1,0,2,1,0,0),\
 (0,1,2,1,0,0),\ (1,1,2,1,0,0),\ (0,2,2,1,0,0).
\]
The added costs are \(30,2,6,2,6\) rather than \(30,2,6,2,14\), with exactly the same endpoint occupancy and the same worst step. In particular the walk can then resume the canonical choices of occupancy, retaining suitable actual blocks, and the saving survives. The fixed-frame panel can therefore require either a worst-step budget alone or a worst-step budget plus a cheaper entire itinerary.

To replay the table: group the height masses by \(W_j(k)\) to get the stocks. Enumerate bounded occupancy vectors by size, start the empty vector at cost zero, and at each size update the least cost of a target occupancy by the minimum over the preceding occupancies with transition cost at most \(2L-2\). Sum the costs of the explicit greedy occupancies for the middle column. The weighted \(\ell^1\) transition is exact by the retained-block argument above.
