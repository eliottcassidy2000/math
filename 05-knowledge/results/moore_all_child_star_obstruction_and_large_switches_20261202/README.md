# Exact high switches and simultaneous projective-star obstructions

This extends the [marked-child repair](../moore_marked_child_51_and_least_growth_address_20261202/README.md), [saturated seven-star edge bound](../moore_seven_star_affine_harmonic_20261202/README.md), and [backward-edge tournament Hamilton bounds](../moore_orientation_spacers_and_dense_hamilton_bounds_20261202/README.md). It does not prove cofinite Chan–Pak or nonexistence of an unrestricted degree-57 Moore graph.

## What the proposed two-bit action actually preserves

For a tournament skew sign matrix \(S\), switching \(U\) replaces \(S\) by \(D_U S D_U\), where \(D_U\) is diagonal with signs \(-1\) on \(U\) and \(+1\) elsewhere. Only the cut is reversed, not arcs with both ends in \(U\). The labelled cut action has rank \(n-1\) over \(\mathbb F_2\), not rank two. Every ordered triangle product \(S_{ij}S_{jk}S_{ki}\) is invariant. Conversely, matching these products fixes the switching class, since using the arcs to a chosen root as coordinates recovers every other arc; see [Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf/).

Prescribing *all* root incident directions kills the entire cut gauge: the cut bits relative to the root are then fixed. Converse is independent of cuts on \(n\ge3\) and negates each triangle product. It commutes with any chosen switch, giving a four-element action for that chosen cut, but \(H(T^{\rm op})=H(T)\) by reversing each Hamiltonian path. Its four readings have the form \(h,h',h,h'\), so the two involutions are not two independent height controls. Two independent cuts instead form a genuine two-dimensional slice of the larger cut space; there is no canonical symplectic form or canonical choice of that slice in this argument. Even the directed triangle and transitive triple lie in the same switching class and have counts 3 and 1.

For Paley \(QR_7\), whose arcs have differences \(1,2,4\bmod7\), the labelled switching histogram is
\[
 (H,\#)=(45,14),(69,21),(87,21),(135,7),(189,1).
\]
The two singleton cuts \(\{0\},\{1\}\) give the four counts \(189,135,135,87\). Fixing a root in a cut class gives a useful exact partition: an ordered spanning path forces one cut assignment modulo global sign, because the path edges form a tree. Thus all switch counts on the class sum to \(n!\), and the mean is \(n!/2^{n-1}\). This was known in the [repo's switching compass](../session334_switching_compass_and_three_strands_20261114/ROTATION_COMPASS.md). It controls a mean, not which exact integers occur.

The projective fourfold cover is a fractional incidence certificate, not a group action on actual Moore vertices. For an actual graph the distinction is stronger: [Ishida's preprint](https://arxiv.org/abs/2606.29183v2) proves that a degree-57 Moore graph, if it exists, has no involutory automorphisms. In particular the proposed \(V_4\) cannot act faithfully as graph automorphisms. Neither that result nor the cut calculus is a graph nonexistence proof. The earlier local interval [51,52] measures the maximum graph degree of a child with prescribed stars fixed; it is not a dimension or a two-bit orientation space.

## An actual switching control above the requested threshold

For a kernel with vertex \(w\), replace \(w\) by a transitive chain of size \(k\ge1\); every chain member has the original external contacts of \(w\). A fixed cut not containing \(w\) remains the same cut on the other named vertices at every size. Let \(F_r\) count legal layouts of the exterior vertices with exactly \(r\) chosen chain gaps. More explicitly, order the exterior vertices, and mark a gap admissible if the contact into the chain and the contact out of the chain are correct (omit the absent side at either end). A bad exterior arc forces that gap to be chosen, and all other admissible gaps are optional. For a given layout, assigning the \(k\) ordered chain elements onto its \(r\) nonempty runs gives \(r!S(k,r)\), since each run has its unique increasing order. Thus \(H(k)=\sum_r F_r\,r!S(k,r)\). This is an exact walk-through of the port, not a modular selector.

Use arrays of outgoing-neighbor bit masks, with vertices 0 through 7 and \(w=7\).

| Family | Initial masks | Switch set | \(F_1\) before/after | \(F_2,F_3,F_4\) |
|--|--|--|--|--|
| A | \(144,177,163,167,172,65,159,32\) | \(\{1,5,6\}\) | \(95,97\) | \(112,0,0\) |
| B | \(104,229,9,210,39,204,20,85\) | \(\{2,3,4,5\}\) | \(459,461\) | \(492,190,18\) |

All larger \(F_r\) vanish. In particular the two exact pairs are
\[
 (112\cdot2^k-17,\ 112\cdot2^k-15)
\]
and
\[
 (18\cdot4^k+118\cdot3^k+30\cdot2^k-27,\
   18\cdot4^k+118\cdot3^k+30\cdot2^k-25).
\]
The midpoint in B is \(1\bmod3\) for **every** \(k\ge1\); in A the same holds for odd \(k\), and \(k=10715\) is the first odd parameter above \(10^{3227}\). The audit verifies the whole coefficient polynomials and counts literal Hamiltonian paths at the first four sizes of each pair. These are two unbounded exact families of consecutive odd **attained** heights, with a fixed cut and the same growth coefficients throughout. They are not a proof that every odd height has such a witness. For any fixed finite bank of one-chain kernels (including all their switches), each unbounded track is a finite sum of integer coefficients times \(j^k\) with positive leading coefficient and largest base at least 2. It contributes only \(O(\log X)\) heights through \(X\). This explains why a fixed bank cannot give coverage above an arbitrary threshold. The threshold from the backward-edge bound was a lower bound for one encoding, not a cutoff in the whole Chan–Pak spectrum. See [Chan and Pak's conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

## Projective transport: the same reopened slopes must work at every frozen child

The local marked-child result required at least seven restored transport stars, but a full completion must use **one common set of changed stars** for *all* children. This extra quantifier excludes **every choice of nine or fewer edited original center stars**, in the fixed PG(3,7) incidence seed with the root star \(L\) frozen.

Let \(R\subset K=\mathbb F_7[i]\) be the changed center labels. Fix a frozen center \(B_\alpha\). Each of its 48 old affine children \(M_{\alpha,\beta}\), \(\beta\ne0\), retains its parent. Its 50-line spread must omit \(L\) and all other centers, since including another would close a quadrangle through \(L\). Its affine counts can differ from the original target only on \(R\). The target consists of two parent-slope occurrences, one at each eligible nonparent slope, and zero on the circle \(N(a-\alpha)=N(\beta)\). For a frozen other center this follows from whether its unique route from the child is already through a shared projective point or must use an affine line neighbor in the center's bin.

The first six moments (orders 0 through 5) of the actual and target slope lists agree, as in the [marked-child moment argument](../moore_marked_child_51_and_least_growth_address_20261202/README.md). The normalization subtracting \(\alpha x\) and dividing the output by \(\beta\) preserves these equalities by the binomial theorem. The old [free-intercept exhaustive exclusion](../berggren_sixth_moore_deletions_20261202/PACKING.md) rules out equal slope lists. A nonzero difference has at least six negative sites: fewer would give equal multisets by Newton's identities, and every negative entry is \(-1\). Their set \(D\) must be contained in \(R\) and disjoint from the forbidden circle. Since the norm is surjective, this must hold for **every** nonzero-radius circle centered at **every** \(\alpha\notin R\).

- At most six edited stars cannot supply six negative sites and a distinct positive site.
- At seven edited stars, six deficits and one surplus are forced. Subtracting the surplus coordinate and using the moments gives the polynomial \(X^6-c\) for the missing sites. Thus the edited set is one affine line of seven points. Any outside center sees a repeated radius on that line, leaving at most five eligible deficit sites.
- At eight edited stars, any circle through three edited sites must have its center in the edited set. A noncollinear triple exists because an affine line has seven points. Normalize two points to \(0,1\) by a field similarity. In each of the 42 possibilities for the third point, closure under circumcenters of noncollinear triples reaches all 49 sites. The exact audit computes the closure by solving a two-by-two linear system over \(\mathbb F_7\).
- At nine edited stars, any circle through four edited sites must have its center in the set. Normalize two sites to \(0,1\). A lexicographic scan of all normalized 9-sets, forcing every such circle center, takes 750,323 recursive nodes and leaves 69 sets. For each one, enumerate every candidate negative set \(D\) of size at least six and every positive multiset of matching size supported off \(D\), keeping all moments through degree five. There are 24 sets with no such deficit support, 36 with eight possible supports, and nine with nine. Each of the 45 nonempty cases has an outside-centered circle meeting **every** possible \(D\), excluding its corresponding child. The scan prunes only on forced centers that have been passed in lexicographic order or cannot fit in the remaining slots.

This proves a lower bound of **ten** edited old center stars for a full completion under those fixed incidences. It does not settle the frozen degree-52 single-child question and does not force a general Moore graph to contain the PG(3,7) seed.

### Edge count, not just a star count

If one original center \(B_\alpha\) remains frozen, its 48 affine children each supply at least six missing eligible bins. To reach the center of such a bin at distance two, the child must use an affine line neighbor that has moved from a different original bin. There is no route through an incidence point since the center and child are skew. A moved line cannot serve two of the 48 children: that would close a 4-cycle through their frozen common parent. Nor can it serve two missing centers for any one child: every affine line has exactly one center parent, by distance-two uniqueness from \(L\). Thus at least \(48\cdot6=288\) original parent edges must be reassigned in this full-completion model.

There is a stronger bound at small edit counts. Put \(k=|R|\), \(F=49-k\), and let \(M\) be the number of moved parent edges. A moved graph line with original slope \(a\) and nonzero intercept \(b\) intersects exactly the eight original centers on the circle of radius \(N(b)\) about \(a\). If \(h\) of those are changed, it can serve at most \(F-8+h\) frozen parent families, since it cannot serve a family whose center it intersects: then it and any affine child of that center already share a conflicting route via the parent or a projective point, yielding a 4-cycle from a putative adjacency. More directly, that putative route would give the root of this family an additional two-step path to the moved line through the marked child, despite a shared incidence point providing a two-step path already. The possible excess above \(F-5\) is \((h-3)_+\le\binom h3/4\). Each circle corresponds to eight nonzero intercepts and each noncollinear triple determines a unique circle. Hence all moved lines together can serve at most \(M(F-5)+2\binom{k}{3}\) demands, whereas all frozen families together demand at least \(288F\). For \(F>5\),
\[
 M\ \ge\ \max\left(288,\left\lceil\frac{288F-2\binom{k}{3}}{F-5}\right\rceil\right).
\]
In particular a hypothetical full completion changing just ten centers would have to reassign at least 324 original parent edges.

Run **node switching.js** and **node projective.js** for the exact checks.
