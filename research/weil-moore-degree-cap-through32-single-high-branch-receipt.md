# A joint branch receipt eliminates a sole high at deficit 32

2026-12-22. Degree-57 cap now holds through r=32 (previously r=31), using [Kaczynski's reduction to one degree-58 vertex at r32–36](https://github.com/eliottcassidy2000/math/blob/8cae951ddc911ef9ebe3f6eb4f40299a073bb06c/research/kaczynski-moore57-degree-cap-through31-outside-low-commutator.md). This is a cap extension, not unique completion at r30–32, and not an existence decision.

**General single-high theorem.** Let G have n=q²+1 vertices, girth>=5, exactly one vertex v of degree q+1, all others degree<=q, and total signed deficit 2r. Put s=2r+1-q>=0. For s>=2 one necessarily has (s−1)²>=q−4. This improves the previous s(s+3)/2>=r constraint by charging actual branches, not just every missing low pair separately.

## 1. Set-up and exact low/nonlow conservation

Let L be lows, b_u=q-deg(u)>0, P=sum b=q+s, S2=sum b². Put A=L intersect N(v), B=L minus A, a=|A|, b=|B|, W=sum_{B}b_u, z=s-W. The distance-two hole row at v has exactly z entries: H1=q delta+A_graph delta, delta_v=-1. Thus 0<=W<=s, b<=W, and the v-distance-two ball misses z vertices.

Let E_LL be unordered pairs of distinct low vertices at distance>2, and E_NN the analogous pairs of nonlows (including v). Summing H row degrees over L gives qP−a+sum_{u in L} b_u d_L(u), and total H degree is 4qr−S2−1. Subtract the nonlow from the low row total, keeping E_NN, to get **exactly**
 E_LL = q−a+(S2+1)/2+sum_{u in L} b_u d_L(u)+E_NN.
If a+b=|L| then S2>=3P−2(a+b), since each integer b_u>=1 has b_u²>=3b_u−2. Write g=q+1−a for the regular neighbors of v. Therefore the base lower bound is
 q−a+(S2+1)/2 >= (q−3)/2+3s/2+2g−b.

## 2. Charge the regular branch from BOTH sides

The depth-two branches are disjoint by girth. For each regular neighbor w of v let t_w be its number of B neighbors (outside low leaves). Put t=sum t_w and W_reg their total deficit weight; W_reg>=t. Let p be the number of B vertices lying in the branches of low neighbors A. Every B except at most z lies in one of these two kinds of branches, so p+t>=b−z. Every such p gives a low–low parent edge, charging >=2 to sum b_u d_L(u).

Set M=number of holes between B and regular neighbors of v. The exact commutator [A_graph,H]_{v,u}=b_u+1 for each u in B yields
 E_LL <= W+b(1+z)−M+C(b,2)−sum_{w regular} C(t_w,2).
Indeed A–A low pairs have a common neighbor v; the upper bound on holes of u into all N(v) is b_u+1+z; M of those go to regular neighbors, not to A. Among B–B pairs, two in the same regular branch share w and cannot be holes.

On the other hand every regular neighbor w of v has hole row degree exactly sum_{u in B adjacent w}b_u−1. This follows from signed low/high deficits: its high neighbor contributes −1 and every other low neighbor lies in B (triangle-free). It has no holes to A (common v). The nonlow holes of these regular neighbors are pairwise distinct as unordered edges because no pair in N(v) is a hole. Thus
 E_NN >= W_reg−g−M >= t−g−M.

Combine the exact lower + the upper; M cancels. Obtain
 W+b(2+z)+C(b,2) >= (q−3)/2+3s/2+g+2p+t+sum C(t_w,2).
The elementary integer inequality C(n,2)>=n−1 for n>=0 gives sum C(t_w,2)>=t−g, even if some branches are empty. Consequently the right hand side is at least (q−3)/2+3s/2+2(p+t) >= (q−3)/2+3s/2+2(b−z). This is the key shared receipt: moving a B vertex to a regular branch saves a low–low parent charge, but incurs either the same-row nonlow hole receipt or an equal-parent collision.

Now use b<=W and z=s−W:
 W+W z+C(W,2)+2z >= (q−3)/2+3s/2.
Equivalently
 0 <= -W²/2+(s−3/2)W+s/2−(q−3)/2.
For integral W between 0 and s, s>=2, its maximum is attained at W=s−1 or s−2, and equals ((s−1)²−q+4)/2. This proves the theorem without a scalar scan.

At q57,r32, s=8, so the maximum is (49−57+4)/2=−2. Contradiction. Kaczynski's verified multi-high exclusion at r32 leaves exactly the forbidden sole degree-58 case. Thus cap57 holds through 32 missing edges. The inequality no longer contradicts r33 (s10 gives margin14), so do not extrapolate the cap there.

## 3. Prior archive transfers

- [October weighted level-branch carrier audit](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/weighted_branch_carrier_audit_20261020/WEIGHTED_BRANCH_AUDIT.md): keeping decorated group/branch weights rather than unmarked totals. Here treat actual regular and low parents separately before summing their missing-row weights.
- [First 25 Farey determinant seams and square-sum ports](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/first-25-farey-reflection-and-square-sum-seams.md): the cross-matchings and additive relation W=U+V suggest retaining the actual cross-term M, which cancels between the two ledgers; no Farey-isomorphism assumption.
- [Two adjacent hot Gilbreath carries](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/gilbreath-adjacent-hot-carries-exact-reset-budget.md): the common quadratic cooling tariff pays two related channels together, just as the same-branch collision C(t_w,2) and the nonlow deficit receipt jointly pay the outside-low deviation. This is a mathematical mechanism transfer, not prime-sequence evidence.

The new cap allows the [no-full-hole repair through deficit35](https://github.com/eliottcassidy2000/math/blob/f5332a322e8219643cd0b6e31d8c476fee861767/research/weil-moore57-no-hole-uniform-through-deficit35-shared-budget.md) to apply unconditionally at r32 as well. Actual full-full holes at r30–32, k>=58, remain unsolved.
