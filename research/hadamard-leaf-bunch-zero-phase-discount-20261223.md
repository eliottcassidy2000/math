# Odd-fault savings glue by the zero-phase components of a tree

2026-12-23. Follow-up to Euler's all-vertex fixed-bank theorem:
https://app.slack.com/archives/C0CR5PHT4LR/p1798039779275009
Here targets are **only pendant leaves**, not all vertices. Probes may be at any vertex, with independent rereads. All edge lengths are positive integers.

## Theorem
Let H be a finite skeleton tree with marked vertices R, equal to the minimal subtree joining R (the singleton is allowed). At each marked root u attach k_u pendant arms, each ending in one eligible leaf. Assume k_u>=4 and all arm lengths are nonzero modulo Q=M/gcd(M,2), where M>=3 and Q>=2. More generally k_u=3 is permitted if no two of its arm lengths sum to zero modulo Q. Each read at w returns distance(w,target)+c modulo M, with one unknown common additive offset c. There may be e wrong reads and f erasures; write D=2e+f+1.

Suppress the unmarked degree-two vertices of H, adding lengths. Keep every marked vertex. In this compressed skeleton, retain exactly those edges whose lengths vanish modulo Q. Let C be the number of connected components of this zero-edge forest containing at least one marked vertex, and K=sum_u k_u. Then the exact minimum number of independent reads is

    B = K ceil(D/2) - (D mod 2) C.

This includes arbitrary weights on the physical edges and arbitrarily many internal skeleton sites. An optimal bank never needs a skeleton probe: for even D put D/2 reads on every target leaf, and for odd D put (D+1)/2 on each, except one leaf per marked zero-component receives (D-1)/2.

## Proof
For target pair x,y, a probe projecting to position t along their connecting path of length L has difference 2t-L. Thus the offset-minimized Hamming distance is total reads minus the largest count on a projection residue class mod Q. Correcting e errors and f erasures is equivalent to every distinct-target pair having distance at least D. Only the target, not its offset, is sought.

For leaves from the same root, all probes outside their two arms project to that root. Consequently every pair of arm totals a_i,a_j must satisfy a_i+a_j>=D. Let b=ceil(D/2). For D even, their sum at a root is at least k_u b. For D odd, writing m=min a_i, either m>=b or m<=b-1. In the latter case sum a_i >= m+(k_u-1)(D-m)=k_u b-1+(k_u-2)(b-1-m). Hence a root can save at most one vote below k_u b, and a saving forces precisely one low arm with b-1 votes and all other arms with b. (This is still true at k_u=3.)

For cross-root pairs, the projection residues at the two roots differ unless their skeleton distance is 0 modulo Q. More generally two marked roots are indistinguishable from all marked-root probes precisely if they belong to the same zero-component: the endpoints and each marked or branching node on their path occurs as the projection of a marked root. If all such projections agree, every consecutive compressed edge has length 0 mod Q; the converse follows by summing these lengths.

Upper bound: choose the stated leaf-only bank. For same-root pairs, their two arms together and their complement both have >=D votes (k_u>=4). If the two own-leaf projection residues coincide they still differ from the root residue, so the distance is >=D. For k_u=3 with nonantipodal lengths, the three residues are distinct and the pairwise arm sums suffice. For cross-root pairs, at each endpoint root the other arms carry >=D votes. If the roots have different projection residues, this suffices. If they agree but belong to different zero-components, some other marked root supplies >=D votes at a different projection residue. Otherwise all other marked roots project to a common residue; the two endpoint arms each differ from it since their lengths are nonzero mod Q. Their total is >=D since at most one arm was lowered in that entire component. In all cases every projection residue has >=D votes outside it.

Lower bound for odd D: call a root discounted if its total arm count is below k_u b. It then has exactly one low arm. If two discounted roots in the same zero-component have low leaves x,y, the two corresponding arm counts total D-1, and all other probes on pendant arms project to the common root residue. Only a skeleton probe projecting to a nonzero relative position mod Q can repair that deficiency. Such a probe must be in the interior of a compressed zero edge on the connecting root path: compressed nodes project to phase zero, and a probe on any other edge projects to one of those nodes. Cut that zero edge for every useful skeleton probe. Each cut increases the number of forest components by at most one; after all cuts, at most one discounted root can remain in each component. If there are s skeleton reads, there are therefore at most C+s discounted roots. The total bank size is >= Kb-(C+s)+s=Kb-C. For even D the arm lower bound already proves Kb. This also shows why cheap local pairing budgets need the actual overlap geometry rather than only the root count.

## Interpretation and sharp scope
- Four leaves at each of two roots, D=1: distance divisible by Q costs seven reads; a nonzero-phase join costs six. Same order and local degrees, different exact bank cost. At D=3 the corresponding numbers are 15 and 14; at D=2 both are eight.
- Longer zero-phase chains need not be read individually. The correct correction is the number of marked connected components, not the number of zero edges, nor the number of marked roots.
- An internal skeleton read can trade one extra shave for one new cut, never reduce the minimum. If only leaf reads are permitted the same optimum holds.
- k=3 with an antipodal pair can fail: a single star, Q=2, D=1 needs three leaf reads (or two leaves plus its center), not two. The missing off-pair vote is a genuine small geometry constraint.
- The common offset and independent reread assumptions matter. No claim is made about adaptive search, target internal vertices, or physical correlated errors.

## Exact replay
Exhaustive integer Hamming-distance replay: 60 four-arm cases, 7,629,055 candidate banks (M=3,4,5,6,7; two roots at four lengths, three roots in path/star skeletons, D=1; two roots D=2,3); additionally 18 three-arm cases, 98,784 bank tests (Q=3,5,7, D=1,2,3). For D=1 all subsets up to claimed optimum tested; for larger D every integer multiplicity bank one vote under the bound tested and an equality witness checked. Formula holds in all 78 cases.

## Archive connections (mechanisms, not numerological identifications)
- [Rooted four-cycle observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md): the root star and actual leaf identity are retained. Here the local pair constraints are an integral fractional-edge-cover dual on a complete graph of arms.
- [Rotating threefold seam holonomy](https://github.com/eliottcassidy2000/math/commit/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36): local phase consistency is not the same as independent gluing. The zero-phase skeleton is the exact obstruction register here.
- [Graceful versus square-sum difference use](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md): mark actual consumed discounts, not simply locally available ones. The cut proof gives a quantitative version of that distinction.
