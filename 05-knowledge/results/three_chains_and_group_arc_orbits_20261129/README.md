# The 63 threshold, nested unit flips, and the four directions of C₃²

2026-11-29. Companions: [the two nines and the flat 24 pair](../torsion_24_prime_graphs_20261129/NINES.md), [the exponent-61 centered work](../chanpak_midpoint61_latin_20261125/README.md), [ordinal atoms](../atomic_symmetry_descent_20261117/ATOMS.md), and [the phase lift at 37](../divisor36_collatz_cubic_lift_20261129/README.md).

## 1. One physical arc does link 11↔13 and 23↔25, but not all the way to the smallest 63

Outgoing masks on six vertices are (14,60,56,48,33,1) at 23 and (14,60,56,16,33,9) at 25. They differ only on {3,5}. Delete site 1 on both sides; the same surviving arc now gives 11↔13. The centers 12 and 24 thus have a literal common-arc realization. This need not be the inherited 23↔25 realization with common rooted registers (2,50,9).

The test in the other direction is sharp at the smallest size of a 63 witness. In the [order-eight census](../../../01-canon/theorems/THM-344-n8-h63-complete-omega.md), the two 63 classes are the Fibonacci fan and its converse. With rows (102,252,248,241,225,192,128,1) the only absolute-unit reversal is {0,4}, giving 61; no reversal gives 65. On both ends of that edge, every common deletion of two noncontact sites misses the unordered pair {23,25}. This holds for the converse by reversing all paths. Hence an order-eight nested tower 11↔13, 23↔25, 61↔63 using one physical arc at every level is impossible, even though adjacent levels 5 and 6 do fit. The replay checks the 28 candidate flips and the 15 retained-contact deletions directly; it inherits the 63 census rather than re-enumerating it. The two minimum 63 classes are rigid.

## 2. What stabilizes beyond 63, and what exponent 61 actually does

The path spectrum is multiplicative under ordered joins. In particular multiplication by 3 appends a directed triangle. Write every positive odd number uniquely as 3^j a with 3 not dividing a. For each such a, define μ(a) as the first occupied rung, or infinity if the ray never meets the spectrum. Its occupied part is exactly the terminal interval j≥μ(a). If both minima are finite then μ(ab)≤μ(a)+μ(b). In particular:
- μ(7)=2: 7 and 21 are absent, 63 occurs, and every 63·3^j occurs thereafter. This ray never changes back to missing.
- A new missing value on another ray must precede that ray's first occupied rung. The threshold 63 is unconditional for the 7-ray, not for every ray.
- If the least extra gap is a mixed atom 7p, then p itself is already realized. Its ray heals by the second following rung, since 9·7p=63p is realized. The first following rung 21p is not decided by this argument. The other possible least gap in the [atom theorem](../atomic_symmetry_descent_20261117/ATOMS.md) is an ordinary prime other than 7.

For an odd exponent e≥3 put t=2^(e−1), E_e=t(2t−1). The exact integer split is
    E_e−1 = (t−1)(2t+1).
The [Fibonacci fan](../../../01-canon/theorems/THM-4748-two-reversed-arcs-exact-path-counts-the-seven-mod-eight-lines-and-the-mersenne-side-three-arcs-from-transitivity.md) gives the first factor on e+1 vertices (for e=3 use the directed triangle); a single backward endpoint edge gives the second on e+2. This is a uniform ordered-join certificate, on 2e+3 vertices for e≥5. At e=61 it gives 125 vertices; the earlier [strong construction](../chanpak_midpoint61_latin_20261125/SEAM.md) already gives 124, so this is a simpler certificate, not a size record or a unit flip.

More specifically, v₃(E_e−1)=2+v₃((e−1)/2)+v₃(e), by applying LTE to 4^((e−1)/2)−1 and to 2^e+1. The factor 7 occurs on the lower side exactly when e≡1 mod 3, by the order of 2 modulo 7; when it occurs a 63 divides the same lower endpoint. At 61, v₃=3 and v₇=1, so E₆₁−1 is **189 times an integer coprime to 21**. This makes the 63 passage exact for exponent 61 rather than an analogy with the ordinary numbers 61 and 63.

The upper side is different:
    E_e+1 = 2t²−t+1 = Norm(1−t(1+sqrt(−7))/2),
    8(E_e+1) = (4t−1)²+7.
It is 2 mod 3. Every prime r≠7 dividing it is split in Q(sqrt(−7)), equivalently r≡1,2,4 mod 7 by quadratic reciprocity. The prime 7 divides it exactly when e≡2 mod 3 (then t≡2 mod 7), and occurs to precisely the first power by the square-plus-seven identity. Thus at exponents e≡2 there is no 63 buffer on the upper side: its arithmetic factorization in the monoid needs a mixed 7p atom if the upper is to be built by ordinal multiplication of atoms. This is not an obstruction to building the upper directly. At e=61 the upper contains neither 3 nor 7; the replay verifies the exact factor pair 2432582681 × 1092853292237112554142488617. The upper construction and a single arc crossing E₆₁±1 remain distinct problems.

## 3. Group theory in reverse: which edits can and cannot escape

Moon's [realization theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CF0B648313DD8BE07D726932193D9044/S0008414X00035598a.pdf/tournaments-with-a-given-automorphism-group.pdf) says precisely the odd-order groups occur as tournament automorphism groups. But they do not determine the Hamilton count: a full directed spanning order has trivial point stabilizer, so H is the group order times the number of path orbits, not just the group order.

**Marked-arc lemma.** If T' is T with one arc at pair e reversed, then Aut(T)∩Aut(T') is exactly the stabilizer of e in either automorphism group. Any common automorphism must preserve the unique changed pair, and conversely any automorphism preserving that pair preserves the reversal. Since each group acts freely on its Hamilton paths, the intersection order divides both counts. In a unit flip the counts are consecutive odds, hence coprime. The arc therefore has a full-size orbit on **each** side. A residual threefold symmetry supported away from both marked endpoints is disqualifying. If a tournament of height 3h has two reversals to 3h±2, those marked arcs must lie in two distinct full-size orbits; two arcs in the same orbit would give isomorphic outputs. Appending a triangle as an ordered factor does not lift a +2 flip to a +2 flip: it multiplies the gain by three, and an untouched triangle gives a common nontrivial group. For E₆₁, the opposite-side residues mod 3 make this a useful marked-arc filter before any path re-counting.

**Why {3,4,3²} really occurs.** Suppose the arc set offered for edits is one regular orbit of an order-nine group G. Label it by G. The 3-edge subsets invariant under a nontrivial subgroup of the original G are exactly the subgroup cosets of order-three subgroups. Such triple edits preserve at least C₃ and force H to be divisible by 3. In cyclic C₉ there is one subgroup direction and three cosets. In C₃² there are (9−1)/(3−1)=**four** subgroup directions and twelve cosets. This is an actual distinction the order-nine refinement at 37 does not see: its order-nine group is cyclic, whereas a pair of rotating tournament triangles supplies the elementary abelian action. The four here are not a group (C_2^2) acting inside a tournament.

Two physical controls show what the subgroup data do and do not force:

| Carrier, actual automorphism group | Start H | Stable triple edits of its regular nine-arc orbit |
|---|---:|---|
| Two directed triangles with all nine cross-arcs forward, C₃² | 9 | row/column cosets give 27; the two diagonal directions give 45 |
| Nine-vertex cyclic tournament with steps 1,2,3,4, C₉ | 3267 | reverse steps (0,1),(3,4),(6,7), or a translate: 2697 |

The first carrier has group exactly C₃² since its two ordered strong components are intrinsic. For the second, fixing a vertex fixes all its outneighbors because they are transitively ordered, then fixes every vertex by iterating this at the successor. Both controls after stable triple edits have automorphism order 3. In the first, the single edit at (0,3) gives 17, not an automatic +2 move. Thus group theory identifies which simultaneous choices preserve a divisor of the count; it leaves the number of path orbits, which already differs between row and diagonal edits, to the actual arrows. That is the remaining inverse problem, not a failure of the group classification.

Run python3 replay.py for exact row-mask, subset-DP, automorphism and factor checks.
