# Repairing 458,761 to 458,773 with five positive marked rows

**FINITE-EXACT and PROVED on the specified hosts.** Keep the lower 51-site tournament fixed at 65,539. On the 91-site upper board, the septuple repair is possible with the original five marked vertices, including a version in which original mark 8 gains exactly one directed pentagon. There is also a sharp obstruction: equality between the Hamiltonian count and the five-row reading cannot be maintained after each individual arc reversal. This holds for every length of single-flip path starting at the original marked endpoint.

The starting board is the all-four-flipped 458,761 endpoint of the [original labelled Fermat switch](../five_site_fermat_lifts_20261203/LIFTS.md). It is the ordinal sum of a 16-vertex core and a transitive 75-vertex chain. Write \(j(v)=1+d^+(v)\), \(F(j)=(j^3-j)/6\), and \(S=\sum_{v\text{ marked}}F(j(v))\). Each row in this table uses the same five physical marks from its own start to its end. All boards have 91 vertices. At both extreme states of each repair, \(H=2S+1\) and all five summands are positive.

| Flips | Mark labels | Starting indices, in label-list order | Ending indices | Change of rooted directed pentagons |
|---:|---|---|---|---|
| 5 | 27,44,83,90,0 | 12,29,68,75,85 | 12,30,69,74,85 | mark 0 gains one |
| 18 | **60,69,76,88,8** | 45,53,62,74,79 | 45,54,69,70,77 | mark 8 loses 35 |
| 27 | **60,69,76,88,8** | 45,53,62,74,79 | 41,46,62,71,85 | **mark 8 gains one, 56 to 57** |

The last two rows continue the archived sequence from 458,759 through 458,761 to \(458773=7\cdot65539\) with the same five marks throughout the three endpoints. In each repair the upper score changes from 229,380 to 229,386. The lower score remains 32,769. The listed flip lengths are constructive bounds.

## The two core flips and the unit pentagon

Reverse the two arcs \(10\to15\) and \(11\to13\) of the old core. It is a one-back-edge join \(A\Rightarrow B\), whose lone return edge is \(9\to6\). In local coordinates the left root is 6 and the root of the right dual is 1. The rooted profile records the ordinary count \(h\), subset-convolution response \(R\) and number \(e\) of paths ending at the root. The join law is \(h_A h_{B^{op}}+R_A R_{B^{op}}-e_A e_{B^{op}}\). The left triple is \((53,467,1)\). The two right triples are \((657,908,96)\) and \((657,908,84)\). Thus the sole changed term in the full count is \(-e_Ae_{B^{op}}\), giving the exact increase twelve. Each of the two flips alone has a different outcome, 470,647 or 453,841. [THM-4866, one-arc Lorentzian joins, §B](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

Here the pentagons are simple directed cycles counted up to cyclic rotation. The numbers of paths with one to four vertices starting at the right-dual root change from \((1,3,10,29)\) to \((1,3,11,29)\). A directed pentagon meeting both halves uses the unique return edge. Partition it into a path from the left root with \(i\) vertices and a path to the right root with \(5-i\) vertices. For \(1\le i\le4\) the bridge between their other endpoints is available: the only forbidden forward pair is the pair of roots, and at least one other endpoint differs from its root. The only change occurs for two vertices on the left and three on the right. Therefore each of the six outneighbors of 6 in \(A\), vertices 0 through 5, gains precisely one rooted pentagon. Vertex 6 gains six, and vertex 7 retains its count. Every directed cycle of the whole board lies inside the core.

The unit change does not determine the ordinary height. Reversing just the arc \(4\to2\) in the old *right dual* gives the very same short-path vector \((1,3,11,29)\) and hence the same pentagon changes on the entire left half. Its right profile is \((581,786,76)\) and the resulting ordinary height is **397,779**. The endpoint register and the two longer-path statistics decide whether a pentagon change repairs the prescribed target.

## The three-row quadratic lands on the core

For two increases at indices \(a,b\) and one decrease from \(c+1\) to \(c\), the score gain is
\[
 \frac{(2a+1)^2+(2b+1)^2-(2c+1)^2-1}{8}.
\]
The unit-gain equation in the question has right-hand side 9. Repairing twelve ordinary paths requires **six** score units, so the corresponding right-hand side is 49. Here \((a,b,c)=(29,68,74)\) gives \(59^2+137^2-149^2=49\). The directed flips \(45\to44,84\to83,90\to88\) exchange adjacent suffix ranks and give \(435+2346-2775=6\). Spectator ranks 12 and 85 place this correction at exactly 229,380. Vertex 0 at rank 85 is one of the six roots gaining a pentagon. Together with the two core reversals this proves the five-flip row of the table. The prior separated unit construction at 458,759 uses the right-hand side 9. [Earlier three-row fit](../petersen_golden_seams_20261203/SEAMS.md)

## Keeping the five original marks

For the 18-flip witness, in the old orientation reverse
\[
 (6,1),(3,2),(8,14),(8,15),(9,12),(14,10)
\]
inside the core. The destination rooted profiles are \((197,538,12)\) and \((321,736,36)\), yielding \(197\cdot321+538\cdot736-12\cdot36=458773\). The four marked chain vertices have old ranks \((45,53,62,74)\). Move them to \((45,54,69,70)\) by adjacent swaps while keeping their ordering and keeping all other chain vertices in their previous relative order. This takes twelve reversals. The core mark takes rank 77. None of the 16 core vertices has a rooted-pentagon change of absolute value one in this particular witness.

The 27-flip witness returns to the two-core-flip destination. In that destination exchange the roles of core vertices 1 and 8, implementing the resulting labelled orientations by physical flips from the old core. The two old vertices each sit on 56 directed pentagons. The pentagon calculation gives vertex 1 a new count of 57; exchanging the roles therefore gives the *same original physical mark 8* the increase from 56 to 57. This choice moves that mark to rank 85. Comparing the labelled old and new cores gives 13 different arcs. Move the four exterior marks to \((41,46,62,71)\) by the same stable chain reordering, requiring 14 adjacent reversals. In both cases the verifier prints the explicit directed arcs in execution order.

## An infinite supply of paired row equations

For \(T_a=a(a+1)/2\), the identity \(T_a+T_b-T_c=t\) is exactly \((2a+1)^2+(2b+1)^2-(2c+1)^2=8t+1\). The old unit and the required six therefore have right sides 9 and 49. They admit paired symbolic solutions at once: for odd \(v\ge7\) take
\[
 (X,Y,Z)=\big(v,(v^2-5)/4,(v^2+3)/4\big).
\]
These are distinct positive odd integers satisfying \(X^2+Y^2-Z^2=1\). Multiplying all three by 3 and converting back to indices gives a unit jump; multiplying them by 7 gives a six jump. For \(v=7\) the two identities are \(T_{10}+T_{16}-T_{19}=1\) and \(T_{24}+T_{38}-T_{45}=6\). Both are realizable as three disjoint adjacent swaps of suitably chosen marked and unmarked ranks in a long transitive chain: start the positive marks at indices \(a,b\) and the negative mark at \(c+1\). Two other positive marked rows can remain fixed. A core joined to this chain still supplies the entire path count. Prescribing its starting and ending path counts is the additional Chan–Pak realization problem. The finite witnesses above give precisely that extra data at this Fermat pair.

## Why single-flip synchronization is impossible here

A lawful flip would satisfy \(\Delta H=2\Delta S\). With the original marked 458,761 source there are \(\binom{91}{2}=4095\) possible flips. Their lawful counts, partitioned by location, are:

| Arc location | Flips tested | Lawful flips |
|---|---:|---:|
| Inside the 16-core | 120 | 1 |
| From the core to the chain | 1,200 | 0 |
| Inside the chain | 2,775 | 66 |

For the core, enumerate the paths of every induced subtournament by both start and end vertex. For an arc \(u\to v\), sum over partitions of the remaining vertices. The count lost is the product of the counts ending at \(u\) and starting at \(v\) on their respective parts; the count gained uses \(v,u\) in the other order. All paths affected by the flip have one such unique partition. The only lawful core reversal is \(2\to0\), exchanging unmarked twins.

For a core vertex \(u\) and a suffix vertex at rank \(j\), the one-arc join formula gives \(\Delta H=2^{75-j}R_u-[j=75]e_u\). In the transitive dual suffix the rooted response counts subsets containing the root and otherwise above it, and the endpoint count is one only at rank 75. The exact smallest value of \(R_u-e_u\) over the core is 506,148. Any one flip changes \(2S\) by at most \(91\cdot90\): contributions at two marked endpoints have opposite signs. Thus these two quantities cannot agree.

Within the chain an adjacent reversal preserves transitivity and ordinary height. The marked ranks are pairwise nonadjacent, so the 66 lawful moves exchange two unmarked neighbors. A reversal of ranks separated by \(g\ge2\) keeps the original chain path and creates \(2^{g-1}\) others. Choose which intervening vertices occur before the new back edge; all others follow it, each group in its forced descending order. Thus its full \(\Delta H\) is at least \(2\cdot458761\).

All 67 lawful moves exchange unmarked twins, giving an isomorphism fixing *each* marked vertex. By induction every path of individually lawful arc reversals remains in the initial marked isomorphism class. A move to a larger height must leave equality somewhere between its endpoints. This is a statement about individual arc reversals from this particular labelled host with its specified original marks. Vertex changes or simultaneous groups of flips are different operations.

Run `python3 -B verify_repair.py` in this directory. It reconstructs the two marked hosts, recomputes the endpoint path counts and five positive rows, enumerates directed pentagons, verifies the negative control, and checks all 4,095 first moves.
