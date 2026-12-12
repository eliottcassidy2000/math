# Exact three-site optimizers and the quartic Marcus coefficient

For each fixed n>=10 even, the [quadratic/cubic stability theorem](https://github.com/eliottcassidy2000/math/commit/7ab468a04b48e32eb648d85cf3edad84824ca8f9) strengthens to an exact support statement at all sufficiently small total leakage delta. Every minimizer has just three consecutive sites on one parity, with exactly equal leaves. Its center probability c and minimum satisfy
```
c = delta/2 − 3delta²/64 + O(delta³),
min R = 1+delta+5delta²/16+19delta³/256+245delta^4/16384+O(delta^5).
```
The solution is unique up to choice of parity and center, and its phases do not matter.

To prove exact support, the previous cubic proof already forces all minimizing normalized profiles x=d/delta to approach the star (1/4,1/2,1/4), including at length ten. Let u be the mass outside these three sites near this star. Remove it and renormalize the remaining x's to total one. The quadratic coefficient Q=1/2−E goes down by at least c_0 u: E has pair weights 3/4 along parity edges and 1/4 along original-cycle edges. At the normalized star the weighted neighbor mass of any supported vertex is 3/8, while at an unsupported vertex it is at most 3/16 (on the same parity it sees at most one leaf, on the other it sees at most a center and a leaf). The strict margin persists nearby. The smooth phase-free remainder changes by O(delta³ u), using bounded x derivatives of the finite Bernoulli norm ratio after subtracting its first two orders. The phase of either parity contributes at most a constant times delta^(h/2) times the square root of the product of its normalized leakages, with h=n/2; the packet phase is their product. There are at least two outside sites on the heavy parity and every site on the other parity is outside, so all phase corrections together are O(delta^(5/2)u). They vanish after deleting the mass. Thus the quadratic gain strictly outweighs all possible losses for small delta, proving u=0 at an optimizer.

For the exact ratio within the star write a,b for the leaves, s=a+b=delta−c, w=ab. The phase-free Bernoulli norms from the run weights are
```
f=1+delta/2−cs/2+(1−c)w/4,
g=(1−c/2)(1−s/2+w/4).
```
The derivative of f/g in w has the sign of (1−c)(1−s/2)−(1+delta/2−cs/2)=−3c/2−s+cs<0. Hence w=s²/4, so the leaves coincide exactly.

With x=c/delta, expand R as 1+delta+delta²Q+delta³C+delta⁴D+... The coefficients at x=1/2 are
```
Q(x)=1/2−3x(1−x)/4,
Q''(1/2)=3/2, C'(1/2)=9/128,
C(1/2)=19/256, D(1/2)=17/1024.
```
For replay the denominator's second and third coefficients are g2=x(1−x)/4+(1−x)²/16 and g3=−x(1−x)²/32. The ratio gives C=−x(1−x)²/32−g2+Q/2 and D=−g3−g2Q+C/2. Strict quadratic curvature gives a unique smooth minimizer nearby. Its displacement is −C'(1/2)delta/Q''(1/2)=−3delta/64+O(delta²), and the quartic coefficient falls by (C')²/(2Q'')=27/16384 relative to the frozen centered star. Hence 17/1024−27/16384=245/16384.

This is a nearest-neighbor even-cycle statement at fixed length, not an unrestricted Marcus permanent theorem.
