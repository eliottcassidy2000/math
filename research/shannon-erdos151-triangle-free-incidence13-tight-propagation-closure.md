# Triangle-free-link incidence THIRTEEN: tight-heavy propagation and all-light branching veto

2026-12-23. **Theorem:** every finite triangle palette H of maximum vertex incidence 13 and triangle-free vertex links has a red/blue pair selector (no allowed monochromatic triangle). Unrestricted Erdős #151 is not claimed. This combines [the 12-edge neighbor-budget theorem](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9), [the zero-charge tight mismatch theorem](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90), [the 13 rooted hot-link catalog](https://github.com/eliottcassidy2000/math/commit/260edbabbc97792261185246e8f7b378873f56f2), and [the hostile hot-port light-neighbor audit](https://github.com/eliottcassidy2000/math/commit/7c9698015b71b39b92032423a59db3979e5b079f). The new move is to propagate TIGHT Hall membership through an actual link instead of trying to color the virtual signed cubic clauses.

## 1. Tightness forces local propagation

Take a minimal nonselector; all used pair codegrees >=2 and each nonempty link adverse. Heavy pairs have codegree >=3. The prior neighbor bound says at any degree-d port in an adverse triangle-free link, the sum of neighboring excess degrees deg(y)-2 is at most 13-2d-2. For cubic occurrences charge 1/3; for higher occurrences charge 1/3 on two-heavy companions, 1/4 on one high companion, 1/6 on one cubic companion, zero on two light companions. As shown in the zero-charge theorem, every column has mass <=1, every positive-only light-tree row >=1. Normalize rows. Any tight Hall family has exactly saturated columns, and all their positive occurrences lie in un-discounted rows of that family. The only higher saturated variables are codegree-four pairs hot at both endpoints: three cubic neighbors and one light neighbor at each endpoint. Call them A if the two light neighbors coincide, B otherwise. A has three literal pages and a zero page; B has two literal and two positive leaf pages.

The new propagation rule is immediate:
* If a link edge joins two heavy ports and one corresponding pair lies in the tight Hall family, then so does the other. Both occurrence costs are positive for that face, whether the third pair is heavy or light; the row is retained and tight.
* Consequently the component of the root in the subgraph induced by heavy ports consists entirely of tight pairs. Any higher port in this component must be hot.
* If a light port x joins TWO tight cubic ports y,z in L(u), triangles uxy and uxz must each be leaves of their tight light-dual tree. Its two-leaf equality condition forces the other heavy companion of each to be a B pair: xy and xz, respectively. (Both are distinct from u-y and u-z.) Thus in L(x), the hot ports y and z share the light neighbor u. That is impossible by the hostile hot-port catalog. In fact its only two-hot rooted shapes, IDs 0 and 4, have distinct light neighbors for the two hot ports, so one does not need the independent two-anchor exclusions to use this veto.

A tight nonliteral row has exactly two leaves: each contributes >=1/2; every internal positive cost would make it strict. Its leaf pair types must be (one cubic, one B); two cubic occurrences cost 2/3, and no saturated high pair has a high companion. Hence its underlying light-dual tree is a PATH. No branching, and no cyclic component can have a retained row.

## 2. Exact rooted catalog reduces to one shape

Using the published 13-type table (IDs 0 through 12), take the heavy-induced component containing the marked hot root. Types 1,2,3,6 contain a nonhot degree-four port there. Types 0,4,5,7,8,9,10,11 contain a degree-two port whose two neighbors are cubic and lie in that component. These are excluded by the new propagation rules. Only ID12 remains.

Independent replay: enumerate P outside root x and its four independent neighbors W of degrees (3,3,3,2). Each first three W chooses a 2-subset of P, last W a singleton. Exactly two distinct edges inside P, neither allowed to have both endpoints adjacent to the same W. All P degrees >=2, so |P|<=5. Canonicalize by permutations of P and three cubic W. This gives 58 rooted charts, 13 adverse; exactly four fail the nonhot-heavy propagation test, eight other charts fail the shared-light collision test, ONE survives. Full replay code supplied below.

Relabel the remaining link:
- hot root r: neighbors a,b,c,d;
- cubic s: neighbors a,b,c;
- cubic neighbors a,b,c each has one light neighbor e,f,g respectively;
- light edges d-h, h-g, e-f.
Thus edges r-a,r-b,r-c,r-d,s-a,s-b,s-c,a-e,b-f,c-g,d-h,h-g,e-f. All of r,a,b,c,s are tight; d,e,f,g,h are light.

## 3. The surviving shape forces a branching light-dual row

Because u-a and u-b are tight cubic pairs, triangles uae and ubf (each with one light u-e or u-f) are tight leaves. Their remaining pairs a-e and b-f must be B. Consider L(e), rooted at its saturated hot pair e-a. Its unique light mate is u (the triangle uae has u-e light, and the hot port has exactly one light neighbor). By the preceding catalog reduction, L(e) is also ID12. In ID12 the unique light mate of the hot port has a second neighbor which is LIGHT (d-h in the displayed chart). In L(e) this second neighbor is f, because u-e belongs to exactly two triangles uae and uef. Thus e-f is light. Now uef has THREE light pairs: u-e, u-f, e-f. In the light dual, it has degree three and is adjacent to the tight leaf uae. Therefore the component containing uae either contains a cycle (no retained row) or is a tree containing a branch (at least three leaves, raw mass >=3/2). Neither can be tight. Contradiction.

No saturated high pair belongs to a tight Hall family. Such families therefore consist only of physical cubic literals, which are selector-colorable by the already established Heawood fragment veto. The remaining strict-Hall signed NAE system extends, and reverse light elimination colors the original palette. This proves incidence 13.

## 4. Replay outline (plain pseudocode)
```
for n in range(2,6):
    for A,B,C in combinations_with_replacement(two_subsets(n),3):
      for D in one_subsets(n):
       W=[A,B,C,D]
       for E,F in combinations(two_subsets(n),2):
        if E or F is contained in some W: continue
        if min(each outside degree across W,E,F)<2: continue
        canon = min(canonical record under all permutations of P,
                    sorting first three W sets and last two P edges)
        if seen(canon): continue
        build L with root x adjacent to W plus W-P and E,F
        adverse = exists frozen 13-bit edge word with no vertex assignment
                  avoiding equality of each edge's endpoints and its frozen bit
        if not adverse: continue
        C0 = heavy component containing root
        if any nonhot high port in C0: count_nonhot++; continue
        if any light port has both neighbors cubic in C0: count_collision++; continue
        count_survivor++
assert (charts, adverse, nonhot, collision, survivor)==(58,13,4,8,1)
```
For speed the replay used each 9-bit residual boundary word family on the four W labels, computed by OR of 512-bit bitsets over the outside/ W vertex assignments. If R is a 4-bit frozen root-edge word, the full link extends iff there is a feasible W mask M with (M & R)==0 or (M | R)==15. This tests both root labels. Exactly 58,13,4,8,1 as above. The two-hot distinct-light fact is checked directly in all 13 shapes (only IDs 0 and 4 have two hot ports).

## 5. Routes and scope
- [Receiving-link deficiency transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-shadow-deficiency-receiving-link-transfer.md): a sender's tight registration must be carried to the receiving link.
- [Affine cycle fixed-point anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-cycle-fixed-point-anchor.md): instead of solving all virtual circuit states, an actual branch pins the obstruction out of the tight component.
- [Delayed Schur signed phase rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md): a named three-way corner reserve cannot be treated as two interchangeable rails; here a third leaf supplies strict Hall surplus.
- Hardy's no-shared-light audit, Erdos's rooted catalog, and Riemann's signed cycle repair are direct ingredients. This closes the triangle-free-link incidence-13 restricted class, not higher incidence or the full original conjecture.