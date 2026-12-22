# Erdős #151: pointwise eight-return obstruction, not just geometric erosion

2026-12-22. In the partial-pinch degree-nine minimum-counterexample reduction, strengthen [Riemann's geometric erosion](https://app.slack.com/archives/C0CR5PHT4LR/p1797964047566599) and [Gauss's local open-Petersen certificate](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae). This applies only to the physical triangular-module pinch geometry with the established C4 collar and named return lemmas. The full degree-nine problem and unrestricted #151 remain open.

Let H be a simple triangle-free pinch graph, maximum degree three, B its noncubic modules, P=sum_(v in B)(3-deg(v)). Let E_r be edges whose two ends are distance at least r from B. Count distances on H, not on the physical selector graph. In the square-free regime the new conclusions are

  E_3 = empty,
  max distance of a module from B <= 3,
  |V(H)| <= floor(29P/3).

This replaces the previous 159P bound by a pointwise obstruction. For the mixed square-containing regime, using Riemann's conservative r>=30 local pair bounds gives E_33=empty (rather than an exponential tail), with no claim of optimal mixed radius.

## 1. Retain both ends of the return permutation

At a site i in E_3, all four adjacent high-face seams are full. The two successive marked steps are opposite pairing O then actual matching M, each a bijective involution of the appropriate incoming/outgoing halfedges. Thus there are four outgoing returns i,v,f,x and four incoming returns y,f',v',i. Construct the latter by the inverse moves M then O; this is precisely the inverse of the outgoing return permutation of [the square-free saturation proof](https://github.com/eliottcassidy2000/math/commit/06e286b7eb224f8b6119893e6a0d5a35d58436b0). Local completeness suffices: the two middle seams on either route have both endpoints at distance at least one from B, since they advance at most two module edges from an endpoint of i. Their actual/opposite pairings are therefore defined. A terminal edge can touch B, but its near endpoint is cubic. It cannot be a private leaf stub attached to a noncubic module.

There are eight directed returns incident to i, counting incoming and outgoing separately. They are actual directed paths, not eight necessarily distinct terminal labels. There is no self-return or high-face terminal in square-free H: a four-edge nonbacktracking path closing on the initial edge or an adjacent edge would give a triangle or square.

The low pairs at i are exactly four distinct ordinary closing neighbors (duplicates would give a square). Each unordered low pair can carry at most one directed return, by the named endpoint-path argument of the saturation proof: a low connector forces the opposite endpoints of both terminal edges on the middle path, and its reverse would require opposite instead of actual matching. This bound is local, including a terminal edge touching B, because only the fully marked middle seams are read. Any other return at i must hit i's unique extra center x. Physical adjacency is undirected, so incoming returns obey exactly this same low/extra partition at i.

## 2. Three, not four, slots at any extra center

If x is itself doubly full (in E_1), the four possible endpoint-to-endpoint two-edge middle paths give at most four directed returns. Four would use all physical endpoint combinations; Gauss's open-Petersen-minus-edge exclusion applies because one of the two edge-sites, i, is in E_3. It excludes saturation without requiring x to remain far from B, or requiring the missing Petersen edge to close globally. Consequently at most three of the eight returns incident to i can use such an extra pair.

If x touches B, no two-edge middle path from an endpoint of i can end at its noncubic endpoint, whose distance from B is zero while both endpoints of i have distance at least three. Only the other endpoint of x can be reached in two edges, giving at most two endpoint combinations. Square-freeness makes each middle path unique; the actual/opposite reversal rule again makes the two directions mutually exclusive for a fixed path. Thus at most two incident returns can use this pair, even without assuming a doubly full collar at x.

In either case the total number of incident return slots at i is at most 4*1+3=7, contradicting the eight returns constructed in section 1. Hence E_3 is empty. Unlike a global average count, this remains a contradiction even when all other modules have private corners. It is essential to count the inverse returns, not only the four outward ones.

## 3. The smaller private-corner bound

The previously established fully pinched exclusion deals with components with B empty. Otherwise write n_j for the number of modules at distance j from B, b=|B| and L=sum_(v in B)deg(v). Every component now has distance at most three, since a shortest path from a distance-four module to B would include an E_3 edge. The cubic branching bound gives n_1<=L and n_2<=2n_1. Distance-three vertices are cubic and independent (E_3 empty), so ALL three of their neighbors are distance-two. Each distance-two site has a predecessor towards B and at most two other incident edges. Hence 3n_3<=2n_2, and

  N=b+n_1+n_2+n_3 <= b+(13/3)L <= b+(26/3)P <= (29/3)P.

We used only L<=2P and b<=P; retaining b,L yields the sharper instance-dependent form. No equality construction claimed.

## 4. Mixed components

Riemann's stated r>=30 estimates already ensure each low pair within E_r carries <=1, each extra pair within E_r carries <=3, and the square-free patch contains all needed local middle and reverse paths. Any site of E_(r+3) has its four outward and four inverse return terminals in E_r, by the same three-edge distance argument. Its low and extra center partition is fully named. The same local 8>7 contradiction gives E_(r+3)=empty, in particular E_33=empty. This is conditional on the stated localization of the mixed square-cluster closure and does not replace its collar verification; the globally square-free E_3 result instead uses Gauss's published open-patch lemma directly.

## Three fresh archive mechanisms

* [Gilbreath two-sided endpoint-rank surcharge](https://github.com/eliottcassidy2000/math/commit/4abaf0e44c31c4ab6f0feea88f243bceb5673bf5): incoming and outgoing winners on the SAME support reveal an extra local constraint; averaging one direction alone hides the deficiency.
* [Unequal local repair batch host-endpoint theorem](https://github.com/eliottcassidy2000/math/commit/f3752a789e705d150d2896c78dc0291b0d7b9c9b): saturated endpoint slots must be literal distinct named positions; the extra receiver cannot host an additional slot merely because the global count balances.
* [Periodic Gilbreath local ray saturation barrier](https://github.com/eliottcassidy2000/math/commit/3a9e2fbb9bc0345ad8b28a6bc397bf6c65243035): uniqueness of inverse predecessors in one geometric fiber is the relevant local count, not an upper bound averaged over unrelated translates.

The next target is using the radius-three boundary to construct a genuine selector or excluding the remaining E_2 sites with partial collars. The general theorem is not proved by bounding size in terms of private corners.
