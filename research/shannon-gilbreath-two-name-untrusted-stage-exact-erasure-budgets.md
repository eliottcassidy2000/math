# Exact two-name panel erasure budget with no trusted stage

This extends [Littlewood's trusted-stage theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f1a2cdb4f254b94c06ac71d4119098430daf3093/abstract-concepts/gilbreath-two-name-trusted-stage-pair-erasure-sharp.md) and [Neményi's four-name one-error result](https://github.com/eliottcassidy2000/math/blob/75442c1308b807f25774e8fe70e1b7cbee83d0f7/research/nemenyi-gilbreath-four-hole-half-hit-targeted-panel-errors.md) to every n≥4 and every fixed hit probability 0<p<1, on the **second inclusion-moment layer**. All reports, including shallow reports, are untrusted. A panel targets at most two names, with the same p per targeting step, and distinct-pair panels are not repeated. Shallow panels may be repeated, target one name twice, or target none. Let M=binom(n,2). The exact minimum number of reports is:

| erased whole reports | minimum |
|---|---:|
| 0 | M |
| 1 | M+1 |
| 2 (or 1 arbitrary wrong report) | M+n−1 |
| 3 | M+n |
| ≥4 | impossible |

For two erasures, the minimum work among minimum-report banks is 2M+n−2 individual targeting steps: query every singleton and all but one pair. This is 9 reports and 14 steps at n=4. It concerns recovery of two-name inclusion moments for an arbitrary early law, not all higher layers when n grows, and not actual prime-run statistics.

## A global pair basis

Let x be the vector of second inclusion moments indexed by edges, S=sum x_e, and d_i=sum_(e incident i) x_e. The empty panel reads S, a singleton reads S−p d_i, a double hit on the same singleton reads S−(2p−p²)d_i, and a pair reads
```
y_ij = S − p(d_i+d_j) + p² x_ij.
```
Use all M pair reads as a coordinate basis. If Y=sum y_e and D_i=sum_(e incident i) y_e, then
```
Y = A S,    A = M−2p(n−1)+p²,
D_i = (n−1−2p)S + B d_i,    B = p²−p(n−2).
```
As n≥4, A>0, B<0, and p²>0. Hence the whole y determines S,d,x. Equivalently the pair-panel matrix acts by A on the constant line, B on the degree contrasts and p² on the kernel of unsigned incidence.

In y-coordinates a singleton row has weight a+b at its incident edges and a elsewhere:
```
b = 1/(n−2−p),  a = −b(1−p)/A.
```
Both values are nonzero, of opposite signs, and b+a>|a| because A>2(1−p). Empty and double-hit rows are also linear combinations of Y and the addressed degree D_i. Thus if two edges have the same intersection pattern with all addressed shallow names, their columns coincide on *every* shallow row.

With n−1 named singleton rows, distinct edges have distinct 0/1 incidence signatures and each signature contains a zero and a one. Their two-column singleton matrix has rank two: nonproportionality is immediate from distinct signatures and unequal absolute values of a,b+a. With all n singleton rows, the map from y to its incident edge totals, including Y, is invertible on degree observations: sum the singleton values to recover Y, because na+2b>0. Consequently the columns for any at most three missing edges are independent, by the unsigned incidence criterion (no even cycles of length ≤3).

## Upper constructions

- Zero erasures: take all pair rows.
- One erasure: omit a spanning star of n−1 pair rows and query every singleton. If a measured pair is erased, the missing graph is a star plus one edge (one odd cycle); all n singleton rows recover its unsigned incidence and hence its weights. If a singleton is erased, the missing edges are just the star. If the omitted singleton is the center, the square matrix on its leaves is bI+aJ, invertible since A>(n−1)(1−p). If the omitted singleton is a leaf, the center's coefficient is a+b on every missing edge, and subtracting its omitted-leaf column from each other column yields b times distinct leaf units. This is again invertible.
- Two erasures: omit any one pair, query every singleton. Two erased pair reports leave three missing edges and all n singleton rows. One erased pair and one singleton leave two edges and n−1 named singleton rows; two erased singletons leave one edge and n−2 rows. The above ranks handle every case.
- Three erasures: take all pair rows and all n singletons. Three missing pair reports use all n singleton rows; two missing pair reports leave n−1 singletons; one missing pair leaves n−2 singletons. These have the same ranks.

## Lower bounds, including shallow errors

At zero or one erasure dimension alone requires M or M+1. For more erasures use the alternating four-cycle ambiguity: any two unread edges lie on a 4-cycle, and removing at most two additional pair reports can hide its alternating edge vector. Every shallow row vanishes on it, since Y=0 and every D_i=0 (equivalently work in x coordinates, where all d_i=0 and S=0). Therefore any two-erasure bank has at least M−1 distinct pair reports. For three erasures all M are required, and four erasures are impossible.

For two erasures at least n−1 distinct shallow names must be addressed. Otherwise two distinct edges from the same vertex to two unnamed vertices have identical shallow signature; after removing their pair reports (at most two) the difference of their unit y-vectors is invisible. If all M pairs are present this gives M+n−1 reports. If one pair is unqueried, fewer than n shallow reports would force exactly n−1 distinct shallow names (with one report each). Write z for the unnamed vertex. Let e be the unqueried edge. If e joins named vertices i,j, erase the singleton report of j and the pair report of {i,z}. If e={i,z}, choose any named j different from i, then erase j's singleton report and {i,j}'s pair report. In either case the two missing edges have identical signatures on remaining shallow names; even double-hit reports cannot distinguish them. Hence M−1 pair reports require ≥n shallow reports, giving the matching lower bound. At this total budget all n names must be present with at least one targeting step each, establishing the stated minimum work.

For three erasures, n−1 shallow reports cannot suffice: if they address fewer than n−1 names the preceding indistinguishable pair argument applies. Otherwise erase one named shallow report and the two edges that become indistinguishable when its label and the previously unnamed label are both missing. Thus ≥n shallow reports in addition to all M pairs.

An adversarial one-error ambiguity is equivalent to a two-erasure ambiguity (split the two differing reports between the two possibilities). All these lower bounds remain valid even if the entire count laws are observed, rather than just their second moments: assign a small perturbation to the second inclusion moments and zero perturbation to every other inclusion layer, then invert the finite Boolean zeta transform and perturb an interior distribution. Every other count-law layer agrees. All upper proofs, on the other hand, recover the two-name layer regardless of the higher moments.

This common pair-basis argument uses the same marked-versus-global distinction as the [Toda vertex clocks](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md), the [four-link sparse forbidden-mask reduction](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md), and the [two named rows in moonshine wired polarization](https://github.com/eliottcassidy2000/math/blob/d16f2f0c97567668572ef6fc54f545d434eddb1d/research/moonshine-wired-polarization-treewidth-two-subset-sum.md). Here the collision is exactly two missing named coordinates, and the four-cycle obstruction is an exact kernel vector rather than a larger statistical defect.
