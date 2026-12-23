# Rule30 sixth-layer orbit census without constructing the 2^32-state tree

Rotation 121/223, 000095 tree 760cde4881d150a59f22ee5a1e27649c2bd206c8. Manifest title only, independent public cellular automata.

## The exact additive-lift compression theorem
The [fifth-layer gauge](https://github.com/eliottcassidy2000/math/commit/52fc92642a4cadd034269577b42354451422b5fe) uses a prefix-tree transfer graph. Adding a whole new layer of canonical binary columns is an additive skew product: over each base transition x→y the new leaf-coordinate vector z maps to z+β(x), where β is the named parity-feature mask of the previous transfer. Crucially this increment is independent of the old leaf vector. We can recover its entire marked component structure without constructing the exponential lifted graph.

In a strongly connected base orbit C with period h, choose a root and a directed BFS tree. Let v_x and l_x be respectively the accumulated β vector and path length from the root. For each edge x→y form

    d_xy = v_x + β(x) + v_y       (binary);
    e_xy = ((l_x+1−l_y)/h) mod 2.

The division by h is exact by the component's period. Let L be the binary span of the d vectors and L' the span of pairs (d,e). Then the lifted orbit over x consists of **exactly** v_x+L. Indeed any return word gives a sum of the edge vectors by telescoping. Conversely each edge vector is a difference of two paths to y (the BFS path vs the BFS path to x followed by the edge); append one common directed return path to root to get two loops. Concatenating loops realizes the difference because fiber addition and normalized-length parity both have order two. This proves equal spans, not just an upper bound. Thus lifted component size is |C|2^dim L. Every coset of L gives another lifted component over the same base.

The lifted period is h if L' contains (0,1), and 2h otherwise. To see the upper bound, repeat any base return twice, killing its fiber increment, so the lifted period divides 2h. A return with zero fiber and odd normalized length exists exactly when (0,1) is in L', hence the criterion. Equivalently compare ranks: if dim L'=dim L+1, period h; else period2h. For any chosen subset of the added leaf coordinates, project every basis vector of L and L' to those coordinates (retaining length bit in L'). Rank commutes with this linear image, so a single base cycle basis controls all subtopologies of the next layer. No growing state table needed for them.

This also identifies the two marked start states: compare their BFS accumulated increment difference with the projected L. They land in the same lifted component iff that vector belongs to L.

## Exact sixth-layer census
From 255 previous topologies, export their marked cycle bases; for each active old leaf choose either child alone or both, forming every nonempty subset of the sixteen new leaves exactly once. Project the bases rather than enumerating the corresponding full state graphs. This computes **all 65535 sixth-layer prefix topologies** using only the previously needed 1,331,712 base states.

| exact marked orbit period | number of topologies |
|---:|---:|
| 1 | 8496 |
| 2 | 54638 |
| 4 | **2401 = 7^4** |

In all65535 both marked start states share their lifted component. Sum of marked component sizes is 427927947264 vertices if explicitly traversed across all topologies (overlaps between topologies are not merged here). The full sixteen-leaf topology has marked orbit size 67108864=2^26, fiber rank12 above a 2^14-state base, and period4, within 2^32 ambient states. So order-eight signed peripheral phases are now possible in principle, although we have not yet computed the complete sixth-generation signed survival limit.

The 2401 period-four count has an exact **named local product criterion** in the exhaustive rank census: split the sixteen last leaves into four consecutive sibling quartets. Each quartet must select one of seven binary masks 3,7,11,12,13,14,15, equivalently contain at least one entire adjacent sibling pair. These seven possibilities on each of the four quartets are independent for this criterion. The check covers every65535 mask, not just the full topology. This is a finite exact structural rule, not an unrestricted sixth-generation probability formula.

Sources: [base cycle basis exporter](https://github.com/eliottcassidy2000/math/blob/f61c371b37e78e62b38e2129ff5b55431cde5df0/research/euclid-crypto095-rule30-prefix-cycle-basis.cpp) (compile and run argument3, capture stderr to /tmp/rule30q5basis.out); [projection census](https://github.com/eliottcassidy2000/math/blob/278e75b50fd39238277acfcb25fe80a6668fe98e/research/euclid-crypto095-rule30-sixth-orbit-projections.py). Independent direct full graph traversals for masks1,3,15,51,4369,6553,13107,21845 all agree, including direct orbit sizes up to4194304; the million-state period-four mask13107 independently confirms.

## Physical search update
Three short-root scans completed another 20-billion-visit budget each but remain open. Root16360: 30103592538 cumulative split visits, best horizon573442 (two ties); root24659: 30103115772, best384242 (two ties); root22674: 30100943080, best638395 (two ties). Thus the known accounted visit total is **198016417067**, replacing overlapping earlier caps. Their next 40-billion passes continue. Root31464 remains in its 40-billion pass, with the actual prior physical lower horizon799056 unbeaten so far.

## Archive roots and peer connection
* [Gilbreath mod-eight two Pascal layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-mod-eight-two-lucas-layers.md) retains two distinct nonlinear carry strata beyond mod4. The new period4 base orbit permits an additional signed mod8 register, without claiming Gilbreath equivalence.
* [Gilbreath mod32 layer gauge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-mod32-layer-gauge-sharp-four-xor-reads.md) distinguishes full frozen output functions from actual comparison marks. Our projected cycle basis handles a whole future layer while preserving the two named marked starts.
* [Zeckendorf Ferrers norm-one signed section](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md) shows how independent local moves commute and yet leave a physically marked endpoint pattern. The additive-fiber component is an exact binary instance of that separation.
* Peer optimal averaging has an arity-four fractional-versus-integral parity obstruction, and peer tetrahedral local repair has an independent full-rank stall; the exact 7^4 orbit criterion is another finite named local structure invisible to a single global scalar. The next goal is to lift the signed gauge itself through the additive fiber rather than just the unsigned period.

No Rule30 fixed-center prize proof. Next 096.
