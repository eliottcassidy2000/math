# Deficit30 k59/60: unit common-omission high hubs excluded by joint two-/three-spare private-port charge

2026-12-22. A partial actual-hole theorem for the final two low inventories of r30. Let q57, n3250, maximum degree 57, girth≥5, T=60, k=59 or60 lows. Put s=k−57, e=60−k (s=2,e=1 or s=3,e=0). Then there is at most one exceptional low of deficit 2 (k59), or all unit (k60). 

Suppose full-hole active x has t≥s+2 low owners, an ordinary singleton full port, and the unique low hole i of that port is itself omitted by x and is UNIT deficit. This is the unit common-omission high-hub case. It is impossible. The proof does not assume all mates have two owners or exact single-port coverage. Other cases (exceptional omission, covered low edge, multiple full-port coverage, no ordinary port) remain.

For every active u, the q low-star-covered ports have c_u omitted low labels and total extra coverage s−c_u; each low star meets at most one port. Here c_u≤s. Weight w_u=Σ_{L_u}δ and W-degree d_u=w_u−c_u. A high x with t≥s+2 is ordinary-isolated in X, since any active neighbor has ports of size at most s+1. Any single-owned ordinary inactive full port has exactly one low hole. At x's ordinary unit port, commutation identifies i as a common owner of every W-mate y. All such mates share i, extra owner sets outside L_x∪{i} are disjoint; every other ordinary singleton full port of x also misses i, since all holes mates intersect in at most one low.

Full commutator at (x,y) gives B_x^t C_y = C_x^t B_y + (WF)_{xy} ≥1, since x omits i and y owns it. Thus each mate has c_y≥1. Since i unit, it cannot be singleton (a unit singleton with c≥1 has W-degree zero). Let d=d_W(x). Each mate therefore uses at least one distinct extra label from T0=D\(L_x∪{i}); d≤|T0|=k−t−1. Also d≥t−s. This gives t≤30 at k59 and t≤31 at k60.

We have lower t≥27. Indeed any full neighbor of i other than a W-mate is within distance two of x. Such reach must use a low port, at most t, or a nonordinary full port (a double/multiple or exceptional singleton port), at most (s−c_x)+e≤2. Ordinary full ports miss i and cannot serve. Since i is low-owned by y, its low degree is at most s−c_y≤s−1. Therefore 57−s≤d+t+2. For k59 d≤t (one extra weight, c_x≥1); for k60 d≤t−1. Both imply t≥27.

## Joint private-port count

For an active vertex u, a covered low label outside its owner set can fail to be a private (sole-owner) full port only if it is covered by a multi-label port or low port. These labels cost at most 2(s−c_u) altogether: a port of size m≥2 costs m−1 extra labels and contains at most 2(m−1) labels. Add c_u omitted labels. Thus at most c_u+2(s−c_u)=2s−c_u labels outside its owner set fail private full coverage.

At x, i itself already accounts for one omission; in T0, at most 2s−c_x−1 labels fail private full coverage. Exclude exceptional owners as well. The resulting set G0 of UNIT labels l with private inactive full ports at x has size
 |G0| ≥ |T0|−(2s−c_x−1)−e ≥ |T0|−(2s−2+e).
Each such port has hole i.

At a mate y, no ordinary active unit-singleton full port can occur: at such z, C_z=0 contradicts the commutator at x,z since y is a W-mate and neighbor of z. Thus every unit private full port of y is inactive. At most 2s−c_y≤2s−1 labels outside L_y fail private full coverage. Every l∈G0 not owned by y and not in those exceptional slots supplies a private inactive port at y with one hole in L_x, by the commutator at x and that port. Comparing this with the x-port of the same owner l, whose hole is i not in L_x, shows the y-port's hole label cannot itself own any private inactive full port. This comparison is exact even if the test port has an exceptional-weight sole owner.

For any one mate y, the only ordinary labels in L_x lacking private inactive ports there number at most 2s−1 (L_x disjoint L_y). Thus globally the possible hole payers among L_x are at most 2s−1 unit labels plus at most e exceptional labels. Each is low owner of x, so its low-neighbor count is at most s−c_x≤s−1; the total exceptional deficit outside it is at most e. Its H row degree is therefore at most 57δ+(s−1)+e. This gives total payer capacity ≤293 at k59 (three units each≤59 and one exceptional at most116) and ≤295 at k60 (five units each≤59).

Across W-mates y, their full port sets are disjoint since they share i; each l in T0 is directly owned by at most one mate. The distinct inactive hole demand is at least
  d (|T0|−(2s−2+e)−(2s−1)) − |T0|.
For k59, t≤30, |T0|≥28, d≥25, and |T0|≤31, so demand≥25(28−3−3)−31=519 (even compared against 293).
For k60, t≤31, |T0|≥28, d≥24, |T0|≤32, so demand≥24(28−4−5)−32=424>295.
Contradiction. This pays the actual unit-private ports before holographic averages, and uses the single shared spare budget for missed and double-owned labels.

Thus the large unit-common-missing hub type cannot occur in either k59 or k60 at r30. In particular for t≥8 and a unit singleton full port the common mate-owner cannot be covered by a multiple FULL port: it would have at most (s+1)+e holes, none its owner, each hit by at most one mate, while d≥t−s≥5. It must be carried on a low-edge port or omitted (the unit omitted case just excluded; exceptional i at k59 still separate). No full completion claim.

Three archive splices: [private-label firewall audit](https://github.com/eliottcassidy2000/math/commit/bbdc8ee4e6df33275111bd7fa17e15036bfee162) preserves named labels after quotient; [weighted k-nacci correction](https://github.com/eliottcassidy2000/math/commit/29214b7dbba87039a0692bbb65144ee972402c8a) illustrates why weight and ordinary owner multiplicities are distinct; [Erdős #19 bipartite no-slack chart with two private labels](https://github.com/eliottcassidy2000/math/commit/4e3e7e947878e5ec247846ec5f3138a5dd3eef98) motivates spending duplicated and omitted ports in one exact inventory. The transfer of the k58 private-port firewall to k59/60 is the proof mechanism.
