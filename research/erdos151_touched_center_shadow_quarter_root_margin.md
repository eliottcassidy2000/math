# The touched-center shadow test with a quarter-root margin

**Restricted theorem.** Let G have maximum degree d≥9 and order at least floor(d²/2). Fix a degree-d center v. Let I be its free neighbors (vertices joined to v by a triangle-free edge), let m=d−|I|, and let B count exterior vertices adjacent to at least one site of I. Let q count the nonisolated link sites of degree d with a free exterior contact *outside* that shadow. There is a safe (d+1)-set if
```
2B ≤ |I|(d−2) + (m mod 2) − (d mod 2)
q ≤ m/2 − √d/4 − 5.
```
Safe means containing no ambient maximal clique of size at least two. This improves the uniform square-root correction in the [touched-center shadow ledger](https://github.com/eliottcassidy2000/math/commit/0f94fffa5d58891563c9cf4107938b8e9dcd3360) from √(d/2) to √d/4, with an additive allowance of five instead of four. It does not require a global cap on free edges and does not settle the unrestricted marked case.

## Keep the shadow, then price the actual simple-support width

Use the shadow lemma's variables: u counts exterior visitors avoiding I, x counts nonsimple parents in the remaining link, y is the degree-deficiency surplus over the simple-mate count, ε=m mod 2 and s=m(d−2)−ε−2u. The asserted bound on B implies s≤2 and u≥m(d−2)/2−3/2. The cited contact ledger gives −q≤y≤2 and, when x>y,
```
(d−3)x−(d−4)y ≤ 3s+2ε+(d−1)q.
```
If x≥q+3, its left side minus its right side is at least d−9−2q>0 under the displayed q bound. Hence x≤q+2.

The same ledger gives a simple-support edge count F satisfying
```
F ≥ u−m+x−s+y−C*−(d−3)min(x,y+q)−q,
C* = min(binomial(x,2), floor((x+ε)/2)).
```
For fixed x≤q+2 the minimum in this expression over −q≤y≤2 occurs at y=x−q (extending the actual allowed interval to that interval is safe). Hence F≥u−m−s+(5−d)x−2q−C*.

Only parents in the nonisolated part of the link and outsiders avoiding I are used in the support swaps. The isolated sites can thus remain in every proposed safe set and have no new contact. Consequently the [six-cell obstruction](https://github.com/eliottcassidy2000/math/commit/7efecc012e58a9d112c9c310b8919597e3c1f25d) applies: the simple support graph is triangle-free and K₂,₃-free. With w=m−x, common-neighbor counting gives F≤w(√(8w−7)−1)/4≤w√(w/2), taking F=0 if w=0. This is the same codegree mechanism as for [untouched centers](https://github.com/eliottcassidy2000/math/commit/488775f0b2358804051b2470c0587387e9b0df71), but the width w here reflects the retained shadow.

In the difference of the bounds, increasing x loses at least d−5 from the lower bound and saves at most (3/2)√(d/2)<d−5 from the upper. So it is enough to take x=q+2. If the q bound is feasible, q+2≤m, and the comparison becomes
```
L=m(d−4)/2−(d−5/2)q−2d+5,      w=m−q−2.
```
The difference L−w√(w/2) decreases with q on this interval, since d−5/2 exceeds the maximum derivative of w√(w/2). Test the real endpoint q=m/2−√d/4−5. Put t=√d/2≥3/2. Then L≥2t³+9t²−5t/4−15/2, using m≤d, and w≤2t²+t/2+3. By concavity √(w/2)≤t+(t/2+3)/(4t). Subtracting the resulting upper bound for w√(w/2) leaves at least
```
33t²/4 − 93t/16 − 33/4 − 9/(4t).
```
This is positive already at t=3/2 and strictly increasing thereafter. The conclusion follows.

When the isolated count stays bounded, this allows q up to d/2−√d/4−O(1) under the old shadow bound. For small degrees use the [exact finite support ceiling](https://github.com/eliottcassidy2000/math/commit/28b23cb6d5426edfa5b1ea06eab275eb6fdd9606), rather than reading an exclusion from the uniform inequality's failure.
