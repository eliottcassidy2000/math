# Keep the shared-wedge charge when the graph is not regular

This extends [the regular receiving-link bound](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65), with [Euler's nonregular charge](https://app.slack.com/archives/C0CR5PHT4LR/p1797235075058249). The output is a contact-budget test, not a solution of unrestricted Erdős #151.

Let d be the maximum degree, n≥floor(d²/2), U=n−d−1, c=d²−2n+2. Let M be the set of r maximum-degree vertices. For v∈M let t_v be its incident free-edge count and Δ_v=Σ_(a∈N(v))(d−deg(a)). A free edge lies in no triangle. Use
```
J = Σ_(xy free) (1_(x∈M)+1_(y∈M)),
C = Σ_(xy free) (|N(x)∩M|+|N(y)∩M|),
L_v = Σ_(a∈N(v), a∉M, va not free) (deg(a)−2),
Z = Σ_(v∈M) [L_v − (d−t_v−1)Δ_v].
```
If each t_v≤d−3 and
```
(d+1)C − (c+2)J − J²/r + Z < r[2U−(d−1)c],
```
then some maximum-degree open neighborhood extends to a set of size d+1 containing no ambient maximal clique of size at least two.

**Useful clean case.** If each t_v≤2 and d≥5, then Z≤0: each deficient active neighbor of deficiency δ costs d−2−δ in L_v but pays (d−t_v−1)δ, and the latter is at least the former; deficient isolated sites only contribute to the payment. Thus one may entirely drop Z in this range, even with many submaximal sites.

## Charging low receivers back to their senders

Suppose no such extension exists. For v∈M let b_v be its number of exceptional exterior sites (those with a free edge into its link). Let E_v be the sum over ordinary exterior sites of k_w−2 and over exceptional sites of k_w, where k_w is the number of link neighbors. Every ordinary site sees both ends of a link edge. At least U−E_v sites are ordinary with exactly two link neighbors (clean). The exact sender identity with degree deficiencies retained is
```
E_v=c+t_v−Y_v+2b_v−Δ_v,   Y_v≤c+t_v+b_v−Δ_v,
```
where Y_v is the total excess above one of its nonisolated link degrees.

Every clean site w at center v sends one incidence to each of its two link neighbors a,z. If the receiver a is maximal, charge the ordered induced wedge v–z–w in its link; the receiving bound summed over all v is (d−t_a−1)Y_a as in the regular proof. If the receiver a is submaximal, keep the charge at v. It can receive at most deg(a)−2 charges from this v: w must lie in N(a) but cannot be v or any link neighbor of a, and a has such a link neighbor because it receives a charge. The free receivers get no charges. This accounts for at most L_v.

Adding gives
```
2rU ≤ Σ_(v∈M) [2E_v + (d−t_v−1)Y_v + L_v].
```
Substitute the sender identity and the upper bound on Y_v using the nonnegative coefficient d−t_v−3. The summand is at most
```
(d−1)c+(d+1)(t_v+b_v)−(c+2)t_v−t_v(t_v+b_v)
 + L_v−(d−t_v−1)Δ_v.
```
The free-edge endpoint contacts bound Σ(t_v+b_v)≤C: an incident edge is counted at that center, and an exterior exceptional site can be charged to one crossing edge. These cannot use the same contact record. Also Σt_v=J and Σt_v(t_v+b_v)≥J²/r. This yields the required contradiction.

## A test using only order, degree, free-edge count and number of maximum-degree sites

If there are f free edges and a maximum-degree neighborhood cannot extend, the nonisolated sites have at most d−2 exterior contacts each, so 2(U−f+t_v)≤(d−t_v)(d−2), hence dt_v≤2f+c. Thus (2f+c)<3d ensures t_v≤2 under the no-extension hypothesis. Also C≤2(d−1)f+J, since a free-edge endpoint outside M sees at most d−1 maximum-degree sites. Substitute this C bound in the clean case and maximize the resulting concave quadratic over 0≤J≤2f. At n=40,d=9 it suffices to have at least 29, 33, or 38 maximum-degree sites when f=6,7,8 respectively. For these examples the quadratic is increasing up to J=2f, yielding the check
```
170f−4f²/r < 36r.
```
These are unrestricted placements but require a sufficiently large maximum-degree set. They do not cover all graphs with those values of n,d,f.
