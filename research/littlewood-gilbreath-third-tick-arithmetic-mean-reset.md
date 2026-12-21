# A three-tick Gilbreath reset uses the arithmetic mean of two ancestral caps

The [grandparent reset rule](./littlewood-gilbreath-last-reflection-grandparent-suffix.md) skips one column when there is no new reflection after a reset. Carry that same sign information for one more tick. Let the four consecutive columns be x,y,z,w, and suppose r is the last reflection and r+2<t. Write A,G,K for bounds on y(r),z(r),w(r), respectively. Then
```
x(r+3) ≤ min( A, G, floor((A+K)/2) ).
```
Only when the last reflection is in the final two ticks do we retain the old one-tick or two-tick caps instead. Once this three-tick reset has happened, subtract the usual suffix parity charges from r+3 until t. No new parity read is used.

## Derivation

Suppress r in the initial values and write y₁=|y−z|, z₁=|z−w|, y₂=|y₁−z₁|. Since x<y at r and there are no further reflections at the next two ticks,
```
x(r+3) = y−x−y₁−y₂.
```
This is at most y. It is at most z by the two-tick bound and subsequent subtraction. And y₁+y₂≥z₁ by the triangle inequality, so it is at most y−|z−w|≤y+w−z. Adding the last inequality to the z bound gives 2x(r+3)≤y+w. That proves the claim.

For positive v=min(A,G,floor((A+K)/2)), the bound is exact in the local relaxation that retains only these three caps at r. Set x=0, z=v, w=min(K,v), y=2v−w. Then y≤A, z≤G and w≤K. The first reflection is real, and the next predecessor heights are v−w and 0. The height after three steps is exactly v, with no further reflection. For instance A=8,G=7,K=2 permits v=5 with (x,y,z,w)=(0,8,5,2), but not height 7 after three ticks. The strict improvement is due to keeping both dependent predecessor updates, not a refinement of one-bit frequency estimates.

The resulting bound for a longer deadline takes the maximum of:
1. the initial cap minus the whole suffix charge if there is no reflection;
2. the last one-tick and two-tick reset terms;
3. for each older time r, the minimum of the three caps above minus Q(r+3,t).

The new three-cap function is nonincreasing if the individual caps are, so only its plateau ends need be tested in a reverse Pascal pass. This result is a new local certificate; without a replay it does not assert a further extension of the [3,029-gap grandparent result](./littlewood-gilbreath-3029-grandparent-suffix-replay.md).