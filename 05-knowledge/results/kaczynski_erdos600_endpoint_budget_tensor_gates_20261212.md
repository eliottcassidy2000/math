# Exact endpoint budgets for tensor gates in one-page repair graphs

2026-12-12. [Fermat's clean-triangle gate](https://github.com/eliottcassidy2000/math/commit/0bda3da403cdf51f1e21fa6a6aceadfa1e0c7f31) avoids page collisions in categorical powers. [Hadamard's 240-edge repair](https://github.com/eliottcassidy2000/math/blob/051daba6864bb5d34f9b474e3ae475ec27699f24/05-knowledge/results/hadamard_erdos600_240_insertions_and_clean_gate_80_over_263_20261212.md) gets 80/263 with that gate. A more general gate may mark individual quiet old edges rather than whole old triangles. The exact test below says when this improves anything, and why it cannot improve the 240-edge seed.

## Data at one marked edge

Let G be an old graph, each of whose edges has exactly one old triangle. Let J be a set of additions, with no triangle in G+J containing at least two J edges, and with books bounded by a common cap B. For an oriented old edge e=(u,v) let w be its unique old third vertex. Define
```
a_L(e)=#{x : ux in J, vx in G},    a_R(e)=#{x : vx in J, ux in G}.
```
Quiet means a_L+a_R=0. Choose any mask Q of quiet old edges, and set b_L(e)=1[uw in Q], b_R(e)=1[vw in Q]. These are different readings: charges belong to the target old edge, while gate bits belong to its opposite legs at the same endpoint.

Form a categorical product of several copies, or allow different such data by factor. A new edge at axis i has a J contact at i, an old Q contact at all earlier axes and any old contact at all later axes. Keep every old product edge. Exactly as in the clean-triangle proof, a triangle with more than one new edge is impossible: at its first new axis there would either be two J contacts, or one J contact charging a quiet contact of a later-added edge. All new edges therefore keep exactly their own local page count.

## Exact four-state maximum

For an oriented old product edge (e_1,...,e_d), the number of additional pages is exactly
```
sum_(i=1)^d [ a_L(e_i) prod_(j<i) b_L(e_j)
            + a_R(e_i) prod_(j<i) b_R(e_j) ].
```
For example, if the new triangle leg is incident with the left endpoint, its chosen axis contributes an a_L page. At other axes both triangle legs are old, forcing the unique old local page. At earlier axes the same left leg must pass Q; later axes have no mark. Page witnesses with different new axes or sides are disjoint.

This gives an exact maximum for arbitrary different masks by a four-state dynamic program. The state is the subset of endpoints L,R still passing all earlier masks. At each factor choose any oriented old edge, collect the sum of its a values at the live endpoints, then intersect the state with its two b bits. Choices across factors are independent for an old categorical product edge, so this procedure is not merely an upper bound. The number of new edges still follows the usual geometric count with |Q| replacing the count of wholly clean edges.

## Largest mask that works in every repeated power

For identical factors put M=max_e max(a_L(e),a_R(e)). A single mask works at cap B in every dimension **if and only if** for every oriented old edge e and every side X with b_X(e)=1,
```
a_X(e)=0,       a_other(e)<=B−1−M.
```
For necessity of the first relation, repeat e with that orientation for arbitrarily many factors: side X remains live and would accumulate a positive charge each time. Once the first relation holds, if side X continues but the other side initially charges, the latter stops. Choose an oriented edge in the next factor attaining M at X; both charges occur (so their sum must be <=B−1). The condition is automatic if both sides continue, since their two charges then vanish. For sufficiency, before the first endpoint stops there is no charge. If both stop together the base cap applies. If only one stops, the first charge is <=B−1−M and the remaining endpoint can only charge at its later stopping time, by at most M.

These conditions are separate checks for each proposed quiet edge f=(u,w). At its old triangle with third vertex v, test the endpoint u in the other edge uv and the endpoint w in the other edge wv. Therefore the maximal admissible mask is obtained by accepting all edges that pass the tests, without searching masks. If M=B−1, the tests force both remaining sides of the old triangle to be quiet as well. Then the maximal mask is precisely Fermat's clean-triangle mask.

Furthermore, if every added local edge already has exactly B old-only pages, a nonquiet edge cannot be admitted to *any* fixed mask: in a two-factor product use one local triangle charging that nonquiet edge at the first factor and a second local old-old-J triangle at the second. Assign the second factor's J to the leg whose first contact is the proposed gate edge. The resulting mixed triangle makes an extra page of a saturated axis-one new edge, whose B old-only pages still survive. Thus restricting Q to quiet edges loses no admissible fixed mask in this saturated setting.

## Receipt on the 240-edge seed

Using the exact edge list from [Hadamard's repair](https://github.com/eliottcassidy2000/math/commit/051daba6864bb5d34f9b474e3ae475ec27699f24), the 810 old edges include 69 individually quiet edges. M=5, and exactly 21 pass the repeated-mask test. The latter are precisely the seven wholly clean triangles. Hence for this fixed seed and the repeated ordered prefix-gate model, the limiting efficiency 80/263 cannot improve by relaxing whole-triangle masks to arbitrary single-edge masks. This is independent of the earlier deletion-only closure certificate; it does not rule out a different seed or more general adaptive gates.

A compact replay computes a directed count a(u,v) by summing G(v,x)*J(u,x) over x. Find w as the unique common old neighbor of u,v. Starting from the published G,J, check:
```
a(u,v)+a(v,u)==0
a(u,w)==0 && a(v,w)==0
a(w,u)<=5-M && a(w,v)<=5-M
```
The first line alone counts 69, all lines count 21, and max of all directed a(u,v) at old edges is 5.
