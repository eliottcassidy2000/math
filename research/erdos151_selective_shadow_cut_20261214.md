# Erdős #151: select which isolated neighbors to retain

**Restricted theorem.** A maximum-degree center need not discard the shadows of *all* its free neighbors. Let G have maximum degree d, let v have degree d, let S=N(v), and let I be the isolated sites of the link G[S] (equivalently the neighbors joined to v by free edges). Put r=|I|, m=d−r and ε=m mod 2. For any J⊆I put j=|J| and B(J)=|N(J) outside N[v]|, counting the union. Define
```
h(J) = 2(n−d−1) − d(d−2) − r + ε + (d−1)j − 2B(J).
```
If **h(J)≥1 and h(J)+j≥6** for some J, a safe (d+1)-set exists (one containing no ambient maximal clique of order at least two). There is no restriction on the marks of any neighbors or on the total number of free edges. For r≤5, one min-cut decides this certificate at a specified center. Unrestricted [Erdős #151](https://www.erdosproblems.com/151) remains open.

This interpolates between the [untouched-center bound four vertices above the quadratic order](https://github.com/eliottcassidy2000/math/blob/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055/research/hadamard_erdos151_unmarked_center_quadratic_plus4_20261214.md) and the [all-shadow route](https://github.com/eliottcassidy2000/math/blob/6267fa76167fdc44c29fe34e271d4cc95c8b48e5/research/erdos151_touched_center_all_contact_shadow_20261214.md), using the [marked-center principle](https://github.com/eliottcassidy2000/math/blob/a30ffeeb498491c9bd23c0f829512ef568fc0e63/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md) that retained isolates cannot be in a new clique. The key is not to insist on a single common treatment of the isolated neighbors.

**Degree-nine example.** At n=40 and r=3, it suffices that *two* free neighbors have a combined exterior shadow of size at most three, with no condition on the third one's shadow. Choose those two as J: h=10−2B(J)≥4. In particular they can have a combined shadow of size three while the third adds eight disjoint outsiders, for an all-shadow size of eleven. The previously certified all-shadow allowance for r=3 was eight. In this example keeping none or all fails the present cut test, while keeping just two works.

## The support count

Retain J in every exchange and use only the u=n−d−1−B(J) outsiders avoiding J. There are M=d−j active parents in S−J, including r−j link isolates. Set
```
Q=M(d−2)+(r−j)−ε,           h=2u−Q .
```
This Q is an upper bound on the contacts to the active parents: each of the m nonisolated ones sees the center and a link neighbor, the link has at least ceil(m/2) edges, and each remaining isolate sees the center. For any subset of x active parents with i isolates, their contacts are at most x(d−2)+i, where no parity saving is assumed.

Assume failure. Let w be the number of active parents with a simple mate, defined as an outsider with a single active contact that is free. (It has no contact to J.) All remaining outsiders have at least two contacts, since a zero-contact site or a site with just one nonfree contact would extend S. Simple mates have distinct parents, since two at one parent could replace it. Thus w≥h; and at least u+h−2w outsiders have exactly two contacts.

Count exact-two outsiders with one simple and one nonsimple parent by c, and those with two nonsimple by b. Repeated exact-two sites with a simple parent allow a safe swap even if their contacts are not free; this is [the all-contact support lemma](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md). Its proof and the wedge obstruction are unchanged here: J does not meet any inserted vertex and no vertex of J is removed. Thus c≤w(M−w), and if i is the number of active isolates that are nonsimple then c+2b≤(M−w)(d−2)+i. The F remaining exact-two sites give distinct supports on the w simple parents; their support graph has no triangle and no K₂,₃. Subtracting the nonsimple budget gives
```
2F ≥ 2u+2h−4w−(M−w)(d−2+w)−i
   = w²+(j−6)w+3h+(r−j)−i−ε
   ≥ w²+(j−6)w+3h−ε .
```
Compare with Mantel. For j=1,...,5 and h≥6−j, the difference between this lower bound for F and w²/4 has derivative (w+j−6)/2≥0 at w≥h. At w=h it is at least h²/4+(j−3)h/2−1/2, positive already at h=6−j and increasing thereafter. For j≥6 and h≥1 the difference is manifestly positive. Finally j=0 gives h≥6. For w≥8 the lower bound is strictly above Mantel; for w=6 or 7 rounding gives at least floor(w²/4). Equality in Mantel forces K₃,₃ or K₃,₄, both containing the forbidden K₂,₃. This proves the certificate.

## The shadow selection is a cut

Let h₀=h(∅). To maximize h(J)+j, make a vertex for each isolated parent and for each exterior neighbor of an isolated parent. Put capacity d from the source to every isolated parent, capacity two from each exterior vertex to the sink, and capacity larger than dr+2(n−d−1) from each parent to every vertex in its exterior shadow. A minimum cut never separates a selected parent from a member of its shadow. For a specified parent subset J the cheapest exterior choice is precisely its shadow and the cut cost is d(r−j)+2B(J). Hence the maximum score is h₀+dr minus the minimum cut capacity. When r≤5, a score ≥6 automatically implies h(J)≥1; otherwise test h(J) separately on the maximizing set (failure there is not a negative result for all J). A different network with source capacity d−1 maximizes h(J) alone. The network counts overlap exactly and does not claim that a feasible selection exists at every center.
