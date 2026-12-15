# Reverse the two right rails instead of searching their joint states

The [prequadratic three-rail classifier](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md) has a deterministic inverse on each specified final pair of rail defects. This is an exact complement to the [first-charge gate](https://github.com/eliottcassidy2000/math/commit/545c225cf28ddb9aeebc42dd0b3c284e213acf92) and the [one-rail mod-eight observation](https://github.com/eliottcassidy2000/math/commit/e42d03a77ba81edc083039be5d9142006ad8612b).

At level j let U=2^(j-1) and let (V,W) be the observed defects in the two right rails. The previous (v,w) necessarily satisfies 0≤v,w≤U/2 by the height bound in column j−1. The forward maps are
```
V = v or U-v;
W = v+w or v+U-w, with the second option allowed only for v≤w.
```
Thus the two branches are on opposite sides of U/2, after subtracting v in the second coordinate. Invert uniquely with
```
v = min(V,U-V);
z = W-v;
w = min(z,U-z).
```
Reject V or z outside [0,U]. If z>U/2 also reject w<v. At midpoint equality one may always choose plus: the nominal reflected move subtracts zero. Reverse to column 1 and require (v,w)=(1,d). This gives the unique effective two-rail history of every admissible pair, not just one likely representative. A first penultimate charge occurred exactly when some reversed step has V>U/2.

**From the paired defects.** For any one candidate left charge (L_A,L_B), and after removing any charges that hit A but not B, set V=F_A−a−kb−L_A and W=F_B−b−(K−J)V−L_B. The inverse gives an exact O(J)-operation test. The normalized classifier sets A-only charges to zero when it asks merely whether A≥B; for prescribed actual A those charges cannot be silently assumed zero. If the left move is unknown there are O(J) options, for an O(J²) test given normalized endpoint defects.

For the source classifier's inequality version, an alternative to the full joint-state table is to enumerate each left charge and the odd V satisfying
```
1 ≤ V ≤ min(2^(J−1), r−a−kb−L_A, 1+(E−b−d−L_B)/(K−J)).
```
The last bound charges each increase in v to B at multiplicity at least K−J. For each V, W is forced by B and can be checked in O(J). The count of arithmetic operations is O(J²(1+E/(K−J))) with O(J) witness storage, not counting big-integer bit cost. This is a search over final *scalar* defects, not a search over joint states or branches.

**Replay.** Enumerate the forward state sets from (1,d), d=0,1, for J=3,…,10. For every odd V between 1 and 2^(J−1) and every W from 0 to 2^(J−1), test the reverse rule and compare with membership in the forward set. All 350,540 checks agree. The inverse proof is not contingent on that replay.

This is a marked output decoder for the pinned cone. It does not infer the wall or the needed normalized defects from prime labels.
