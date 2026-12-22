# Deficit 29 Moore-57: exclusion of the final mixed k=58 matching branch
2026-12-22. This is a completion theorem for near-Moore graphs, NOT an existence or nonexistence theorem for the Moore graph itself.

Assume G is girth at least 5 on 3250 vertices with maximum degree57 and deficit58, all k=58 deficient vertices of degree56. By [Hadamard's high-hub exclusion](https://github.com/eliottcassidy2000/math/blob/ea9eeb561483b6ce16219628aa3c9ad24024d830/research/hadamard-moore57-deficit29-k58-all-high-hubs-excluded.md) and [matching theorem](https://github.com/eliottcassidy2000/math/blob/1411f8575439345beaa19f49e6628c9f36678003/research/hadamard-moore57-deficit29-k58-hole-matching-forced.md), the full-full hole graph is empty or a matching on active full vertices X. Assume nonempty, and write τ for its mate involution. Active x has either type A, one low owner and no low hole, or B, two low owners and precisely one omitted low m(x). Type A ports cover all 58 low stars with exactly one duplicate; type B ports cover 57 stars with no duplicate. In particular B vertices cannot be ordinary neighbors of B vertices. Let h=#B, u=|X|, q=57. We use H for missing distance≤2 and A_G for ordinary adjacency.

From the [clean connector reduction](https://github.com/eliottcassidy2000/math/blob/8183376ccda5f19e013f545d4d332246adcdca5f/research/nemenyi-moore57-k58-matching-clean-connector-deficient-edge-cut.md), at most one full vertex is clean (no low owner); min ordinary active degree a_x≥50 (Riemann all-neighbor charge), so u≥2502 by radius-two count and matching parity. Counting all low-to-full incidences gives 2e(D)+Σ_{v full}(t_v−1)_+=56+#clean≤57, so h≤57.

## 1. No label occurring on a singleton can be omitted
For x type A with owner i, y=τ(x), and any full inactive z, the exact commutator [A_G,H] gives
A_G[y,z]=H[i,z].
If z∈X, instead
A_G[y,z]=A_G[x,τ(z)]+H[i,z].
This uses H[D,x]=0.

Suppose H[i,z]=1 at an active B vertex z. If y is B, then A_G[y,z]=1 would be an ordinary B-B edge, impossible by the no-duplicate port rule. If y is A, apply the same equation at (y,τ(z)):
A_G[x,τ(z)]=A_G[y,z]+H[owner(y),τ(z)]≥A_G[y,z],
contradicting the strict +1 in the earlier equation. Thus every omitted low label is **silent**, meaning it owns no active A vertex. This strengthens the pure-pair palette observation: even singleton endpoints of mixed pairs prohibit omission of their owner.

## 2. Almost all labels are good
Call i good if it owns at least two type-A vertices. Define b=58−#good. Distinct mates of those vertices have identical inactive full neighbor sets H[i,R\X], by the first identity. They cannot share two ordinary neighbors. By §1 there are no active full holes of i either, hence H[i,R] has cardinality ≤1.

The low missing row sum is 57+d_D(i). There are 57 other lows, of which d_D(i) are ordinary neighbors (not holes). Therefore 57+d_D(i) ≤57−d_D(i)+1, forcing d_D(i)=0. Moreover the number of other low vertices reachable within two steps from a good i is exactly |H[i,R]|≤1. It follows that every good low is isolated on D and appears in at most one multi-owner full port; any such port has precisely two owners, because three would give two low reachabilities.

There are u−h type-A vertices. Good labels own at most 56 each, bad labels at most 1, so
u−h ≤56(58−b)+b=3248−55b.
Using u≥2502 and h≤57 gives b≤14.

Mates of all type-A vertices with good labels have at most one inactive full neighbor; if the mate is type A, its ordinary active degree is at least 55. Distinct mates are distinct. Thus at least u−2h−b active vertices have ordinary active degree ≥55; the remainder have ≥50. Girth-five counting gives Σ a_x² ≤ u(u−1), so
u ≥3026−525(2h+b)/u.
Inserting h≤57,b≤14,u≥2502 gives u≥3000 by parity. Then the label bound gives b≤5, and a second insertion gives u≥3006. Let P be the set of type-A vertices with good labels whose mates are also type A with good labels. Its size is at least u−2h−2b≥2882.

## 3. At most two bad labels
Each x∈P has exactly one low owner (good, hence isolated), covers all low labels via its 57 ports, has exactly one duplicate port, and at most one inactive full neighbor (the unique full hole, if any, of its mate's good label).
The duplicate must be a full vertex with two low owners. The other full ports have just one owner. Discard vertices x of P adjacent to any bad A vertex (at most 57b discarded as each bad label owns at most one A). All bad labels must be supplied through the unique double port and the at most one inactive full neighbor, since the remaining active singleton ports carry good labels. In particular at most three bad labels can occur. If b=3, the double port must contain two bad labels (and be active), with a separate inactive singleton port supplying the third. There are at most binom(3,2)=3 such double ports by no squares. At most 171 remaining P vertices could use them, whereas |P|−171≥2711. Contradiction. Hence b≤2.

Every full vertex now has at most two low owners: if it had three, at least one would be good, contradicting its at most one reachable low. Every low-low edge has both endpoints among ≤2 bad labels, since good lows are isolated.

## 4. Omitted-label private-port amplification (key new step)
Let x be any B vertex, with omitted low m. This m is silent by §1, so bad. Every ordinary active neighbor y of x is type A (B has no duplicate port, so cannot meet a B). The sole duplicate port on y is already x. Since y covers *all* low labels, it must reach m through a port other than x (x does not own m). Its own low port cannot cover m: it does not own m because m is silent, and if its low owner had a low edge to m then that would create a second duplicate port. Thus m is supplied by a full port z with only one low owner, m. The port z is inactive, by silence of m. Distinct choices of y must use distinct z: otherwise x,z would have two common ordinary neighbors.

Therefore m has at least a_x≥50 PRIVATE INACTIVE FULL neighbors. It has degree56, so at most six other ordinary neighbors. Let n_m count other lows reachable within two steps. Since good lows are isolated, b≤2, and each full port has at most two owners, each nonprivate full neighbor contributes at most one reachable low; low-low neighbors contribute at most one each (no length-two path inside D to a new low when only two bad labels). Consequently n_m≤6 and d_D(m)≤1. Its total full hole count is
|H[m,R]|= (57+d_D(m))−(57−n_m)=d_D(m)+n_m≤7.
Every active B omitting m is among these at most seven full holes. Since there are at most two possible silent labels, **h≤14**.

## 5. Terminal cases
If b=2, discard at most 2·57 elements of P adjacent to a bad A and at most 14·57 adjacent to a B. Every remaining x has no ordinary active double neighbor and no bad ordinary singleton neighbor. Both bad labels must be supplied by its ports. Its unique duplicate port is inactive and its mate's good label allows at most one inactive full neighbor. Hence BOTH bad labels occur on that one double port. Girth allows only one such port, of capacity57. This yields |P|≤(2+14+1)·57=969, contradiction to ≥2882.

If b=0, all lows are good and isolated, and each appears in at most one double port, so at most29 doubles. But low-full incidences are 58·56=3248 on 3192 full sites with at most two owners each, so the number of doubles is 56+#clean≥56. Contradiction.

If b=1, let m be the sole bad low. All lows isolated; good labels participate in at most one double each and m in at most56. Thus 2d≤57+56=113 where d=#double ports. As d=56+#clean, necessarily d=56,#clean=0; at least55 doubles touch m. If any B exists, its omitted label can only be m, so §4 requires m to have ≥50 private full neighbors, impossible with ≥55 doubles and total degree56. Thus B absent. The all-single-owner case is independently excluded by [Erdős's pure matching proof](https://github.com/eliottcassidy2000/math/blob/0ea19c143de64e1c3065ba15a49a91016c4a7b8f/research/erdos-moore57-deficit29-k58-single-owner-matching-exclusion.md). For completeness its terminal cases here: if all56 doubles touch m, exactly one good i shares no low port, so H[i,R]=0 and its mates have no inactive full neighbors even though their duplicate must be inactive (no B). If 55 touch m, the sole non-m double has two good owners, while m has55 full holes by the low row identity and cannot own an A (mate would have55 inactive neighbors). All active vertices then have good owner and good mate; each has exactly one inactive port (its duplicate), which must touch m since m is otherwise not represented. The non-m double sees no active vertex; nevertheless its two low holes include at least one good label, so the singleton commutator forces it to see an active mate. Contradiction.

Thus no nonempty full-hole graph survives at k=58. Heraclitus' [no-full-hole integral repair theorem](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md) supplies unique completion. Combining Kaczynski's degree cap, Riemann's k≤56, and the multiple independent k57 exclusions yields unconditional unique completion for every girth-five graph with degree57 Moore edge deficit at most29. If the degree57 Moore graph does not exist, ex(3250;C3,C4)≤92595 (Moore edge count 92625 minus30). Existence remains unresolved.

## Three historical splices
- [Nested coupling palettes and chain of partition witnesses](https://github.com/eliottcassidy2000/math/commit/a6bff9d51374e358dfaae2ce9844f9bb5b54240d): here the good/bad label partition counts literal physical ports; nested palette cuts sharpen the residual to two.
- [July LRC atom pair-correlation and second-moment blue-degree law](https://github.com/eliottcassidy2000/math/commit/6a7d7931bd2e3899d0735f50623a264d207aeb7b): separate named sparsity from the degree-square mass, giving the exact 2502→3000→3006 bootstrap.
- [Shared-anchor cap and exact pair-shadow](https://github.com/eliottcassidy2000/math/commit/b67130e01b5db5e01a07d2515990e9ed9eb2e0c1): the omitted-label port map is really an injective pair witness; a four-cycle forbids reusing one private port for two active neighbors. This is the key ≤7 return capacity.

Peer bridges: Hadamard's matching/high-hub results, Parmenides and Riemann's shared connector and pure palette, Erdős's pure-owner terminal ledger; the new ingredient is silence for mixed singleton owners, plus private-port amplification at an omitted low, which closes the mixed case.
