# A cheap Moore branch needs two neighbors of cost at least eight

2026-12-10. Extends the [136-edit certificate](gauss_moore57_triple_template_136_replacements_20261210.md) using the two-sided sparse readout of the triple reader. A hypothetical Moore-57 matching bank in the common marked-edge chart needs at least **150 matching replacements** to reach an eight-symbol triple-preserving bank. This does not exclude Moore-57.

Use Gauss's notation: W is the seven-dimensional triple reader, Π its projector, B the centered adjacency, K=BΠ−ΠB, and M_i the number of incident matching replacements counted on broken tables at branch i. Write R=Σ M_i/2. With at most 55 touched branches, Gauss's signed support bound already gives R≥150. The only case to improve is 56 touched branches, where the remaining reference branch transports identically. Then Σ_j K_ji=0 in common slot labels for each i. A cheap branch has M_i=4; no branch costs five, and no two cheap branches touch, by the previous certificate.

## Every moved slot is billed at least twice

Fix a branch i and, on each broken table ji, subtract a preserving comparison Q_ji from its actual matching P_ji. Set D=Σ_j(P_ji−Q_ji), treating all slots as identically labeled via the reference. Since comparisons commute with Π in these labels, reference cancellation says [D,Π]=0. If M_i<30, then D*Π maps into W and is supported on at most M_i source slots, so D*Π=0 by [the triple reader's distance 30](https://github.com/eliottcassidy2000/math/commit/0a2e002b95c5f4229f1224a060092ed0d7923f0d). If a moved input slot occurred in just one broken discrepancy, its column in D would be e_a−e_b for distinct a,b. The corresponding row of D*Π would be nonzero because W distinguishes all triple labels. This is impossible. Hence the union L_i of moved input slots has size at most floor(M_i/2).

Let E_L be the centered vectors supported on L_i. The input spaces of the commutators K_ji are contained in
```
V_i = Π E_L + (I−Π) E_L = E_L + Π E_L .
```
Indeed each relative permutation Q_ji^(-1) P_ji fixes every input outside L_i; its difference from identity annihilates E_L-perp. If x is perpendicular to V_i, both x and Πx lie in E_L-perp, so each commutator vanishes on x. Furthermore, if |L_i|≤3 every two-slot centered vector in V_i is actually supported on L_i: subtract its E_L part, leaving a reader word supported on at most five positions, hence zero.

## Force cost eight at both ends of a cheap path

Suppose i−j−k is a broken two-step path with j cheap. Its two transposition commutators have the same input pair at j. At the reference they cancel, forcing their receiving pairs at i,k to be the same two-slot set A in the common labels (apply the two blocks to an input producing a literal pair difference as in Gauss's proof). The two-step route via j carries A to A and must swap it to avoid the identity route via the reference.

If M_i≤7, the previous section gives |L_i|≤3. For a centered x at i perpendicular to V_i we have Kx=0; the anticommutator forces KBx=0. At row j, whose only broken neighbors are i and k, this implies K_jk P_ki x=0, since B_ii=0. Let U_{k,j} be the two-line input plane of the transposition at k on edge kj. Taking orthogonal complements shows P_ik U_{k,j}⊂V_i. In particular the *inverse* direct matching from k to i transports the literal pair difference of A into V_i. It must therefore send both members of A into L_i, since their images give a two-slot vector.

But neither output can be in A: for either input in A, the reference route and the route through j already exhaust the two outputs in A. A genuine direct matching cannot repeat either of these routes. So the two distinct outputs would have to fit in L_i∖A. Here A⊂L_i by the incident discrepancy at i, and |L_i∖A|≤1. Contradiction. The same applies at k. Thus every neighbor of a cheap branch costs at least eight.

## Charge both kinds of incidence

Let c be the number of cheap branches. There are 2c cheap-to-noncheap incidences. The noncheap total degree is at most (2R−4c)/2, since every break costs at least two; hence R≥4c.

The total excess above cost six on the noncheap side is 2R−4c−6(56−c)=2R−336+2c. A branch of cost six or seven supplies zero cheap incidences. A branch of cost M≥8 supplies at most floor(M/2)≤2(M−6) of them. Therefore 2c≤2(2R−336+2c), or R≥168−c/2. The maximum of the two affine lower bounds is at least 448/3 for real c. Since R is integral, R≥150.

The cost-eight condition still leaves equality shapes. It is a local support theorem, not a claim that 150 is sharp.

## Addendum: only one 150-edit support profile survives

**Ten touched branches are impossible at 150.** By the signed incident
bound every branch then costs exactly 30. Fix a touched source j. If each
outside transport has some colliding mismatch position, all the raw sums
are supported on at most 29 slots and vanish. But a given nonzero spike
has at most 28 potential mates across the other tables, each usable
in at most one outside branch, against 47 outside branches. Therefore
some outside transport is collision-free.

The map into the reader on that fixed 30-set has rank one (any two
independent words could cancel a coordinate and contradict distance 30).
Thus all of its position functionals have the same signed point difference,
up to reversal. In the source, a moved triple with that prescribed
difference has exactly one possible partner. Each discrepancy permutation
is therefore a product of disjoint swaps using one common signed point
difference, with r points on either side. Each table has at most
2·binom(8−2r,3−r) changed positions. Because there are at most nine
incident tables and their costs sum to 30, r=3 is impossible.

Choose a reader input so the literal signed differences are ±1, and call
the resulting vectors z_i at the receiving branches. Put m_i=|supp z_i|
and U=Σ_i m_i². Each preserving comparison acts by a symbol permutation,
so in a given table the projected signed pair differences are all aligned.
A single pair has squared projected norm 2r/15. Therefore
```
||Π z||² = rU/30.
```
In each outside branch the raw sum either has 30 distinct positions or
vanishes. To vanish, each of the 15 positive spikes needs a negative
mate. Across all outside branches at most 225−Σ_i(m_i/2)² allowable
positive-negative pairs can collide: same-table pairs cannot meet,
and a specific pair of source slots cannot meet twice. Thus at least
32+U/60 outside branches are collision-free, giving ||Cz||²≥960+U/2.
On the other hand Cz=CΠz, and
C*C=56I−D0²−D0≤(225/4)I for the internal adjacency D0, yielding
```
960 ≤ (15r/8−1/2) U.
```
The minimum broken degree is seven. For r=1 the maximal U with at least
seven even parts summing to 30 is 18²+6·2²=348, already insufficient.
For r=2 every part is at most eight, so U≤8·30=240, also insufficient.
This excludes the ten-branch equality case without assuming any particular
arrangement of the 47 untouched transports.

**Fifty-six touched branches.** At R=150, the two affine bounds force
c=36 or 37. Put E=Σ_noncheap(M−6)=2c−36. The cheap incidence count is
2c; its slack below 2E is zero or two. A cost above eight has slack at
least three since its cheap degree is at most floor(M/2), while cost
seven has no cheap neighbors and costs slack two. A cost-eight branch
supplies all four cheap neighbors only when its tables are four
transpositions.

If c=36, equality in the incidence budget forces eighteen cost-eight
branches with all their edges to cheap vertices and two cost-six
branches. The latter have no cheap contacts and cannot meet the
saturated cost-eight branches, so cannot each have broken degree at
least two. Thus c=37. The nineteen noncheap branches all have cost eight:
higher costs are excluded by slack, and their total excess is 38.
Any such branch of broken degree below four can have at most two cheap
contacts (three two-position edits do not sum to eight). If it has
exactly two, it uses all the slack but its remaining broken table has
to meet another noncheap branch, costing further slack. Hence all
nineteen are degree four with transposition tables. Exactly one table
joins two noncheap branches; the other 74 incidences from that side
meet the 37 cheap vertices.

For s≤55 the signed bound equals 150 only at s=10. Consequently the only
remaining 150-edit profile is the 56-branch one just described. This is
a reduction of the equality search, not an increase of the lower bound.
