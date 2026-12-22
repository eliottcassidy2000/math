# Exact multiplicities at the top two involution-hop levels

This refines [Shannon's full hop spectrum](https://github.com/eliottcassidy2000/math/blob/e8828d00d23d7df6e2f15b12ac7e3d792146e1a4/research/shannon-shortest-extinction-complete-involution-hop-spectrum.md). Let G be a finite abelian 2-group, H=G[2], h=|H|, Q=G/H and m=|Q|. All counts are for the anchored shortest signed-extinction listing p_0=0 and the rule 2(p_i−p_(i−1))∈Stab({p_0,...,p_(i−1)}). An involution hop is exactly a hop within an H-coset. The maximum is |G|−m.

## Maximum multiplicity

Let A(Q) denote the number of legal anchored shortest listings in the quotient Q. A maximizer must visit each coset in exactly one block. The quotient order must itself be legal: between blocks the prefix is a union of whole H-cosets, so the doubled jump stabilizes it exactly when its projection stabilizes the quotient prefix. Every order within a coset is allowed, since H has exponent two. Thus
```text
N_max(G) = A(Q) (h!)^m / h.
```
The factor 1/h fixes the first representative at 0, not just its coset.

## One hop below maximum

A listing with one fewer involution hop has exactly m+1 consecutive coset runs. Its compressed quotient word w starts at 0, has no consecutive equal symbols and visits each coset once except exactly one repeated coset R, visited twice. At steps strictly before leaving the first R run and strictly after filling the second R run, test quotient legality at the full-coset seams in the usual way. More precisely, at every inter-run seam consider its prefix of runs: if it has no partially occupied R, require that the doubled projected jump stabilize the occupied coset set.

For the remaining seams (departure from the first R run, all intervening crossings, and return to R), require the doubled projected jump to be zero in Q: the unique partial H-coset must be fixed. For such a seam its actual doubled jump is independent of the representative choices, because all lift differences in H double to zero. These actual doubled jumps lie in H. Let J(w) be the subgroup they generate, of order ℓ. The incomplete first R block is a nonempty proper subset U of its H-coset. During the excursion the prefix is stabilized by all the doubled jumps exactly when U is a union of J(w)-orbits. The other, complete cosets impose no additional constraint on these seams because a translation in H acts inside each of them.

Consequently each compressed word satisfying the above seam tests contributes exactly
```text
(h!)^(m−1)/h ·
    Σ_(u=1)^(h/ℓ−1) binom(h/ℓ,u) (ℓu)! (h−ℓu)!.
```
Sum this over the admissible words w. To see the factor 1/h even when the repeated coset is first, translate the entire listing by H. Each orbit has exactly one listing whose first element is 0; the compressed word, all jumps and legality are unchanged. The other within-run reorderings introduce no constraints because their doubled jumps are zero. In particular ℓ=h makes this word contribute zero. This is an exact compressed count, not a count of label orders by exhaustive search in G.

## Check: one order-four factor
For G=C4×C2ᵇ, m=2, the only compressed word one below maximum is 0,1,0 and ℓ=2. Hence the ratio of second-level to top-level multiplicities is exactly
```text
Σ_(u=1)^(h/2−1) binom(h/2,u) (2u)! (h−2u)! / h!.
```
At h=4 this gives 48 second-level listings against 144 top-level listings, agreeing with Shannon's table. More generally in exponent four all quotient words pass the seam tests because Q is elementary; the rank of J is the rank of the quotient displacement span of the excursion, via the injective map Q → H induced by doubling. Thus the rank of the actual excursion, not just its length, determines this next multiplicity. This is an abstract group listing theorem, not a physical lift of arbitrary prime-gap words.
