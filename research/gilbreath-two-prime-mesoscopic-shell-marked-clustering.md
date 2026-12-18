# At the two-prime mesoscopic scale, total counts can lose the marks

This sharpens the [shrinking-shell estimate](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) and distinguishes it from the [marked residue law](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md). Fix positive a,b, with irrational α=a/b, and consider n,m≥1 with
```
T−ℓ < an+bm ≤ T.
```
For prime support of size two, a and b are the prime logarithms; a fixed signed drift multiplier merely translates T. The expected shell count is ℓT/(ab). Call the law fully mesoscopic if for every ℓ→0 with ℓT→∞ the count has that asymptotic and the scaled depth (T−an−bm)/ℓ and marked share an/T converge jointly to independent uniforms.

**The fully mesoscopic law holds if and only if α has bounded continued-fraction partial quotients.** If the partial quotients are unbounded, there are shells of growing population with the correct total asymptotic and uniform scaled depth, but with the share tending to *any prescribed interior point* u. On each of those shells the exponent marks modulo any fixed M≥2 lie on a single affine line of M points, not the full M² register. This criterion does not assert which alternative holds for a particular pair of prime logarithms.

## Rotation model and the sufficient condition

Set h=ℓ/b, N=floor(T/a). For all but O(1) boundary indices n in 1,…,N, the existence of the unique eligible m is the condition that nα mod 1 be in the oriented circle arc (T/b−h,T/b]. A fixed fractional restriction on an/T restricts n to one consecutive interval. A fixed depth restriction chops the arc to one subarc of length at most h. All implied constants can depend on a,b.

A full block of q iterates, for a convergent denominator q, differs from a rotated 1/q mesh by at most 1/q in circle distance, so its error for any arc is O(1). A remaining shorter block has at most O(hq+1) hits, by embedding it in a full block. Thus for any consecutive subinterval of 1,…,N and any subarc of length ≤h the absolute error from length times number of iterates is O(N/q+hq+1). With bounded partial quotients, choose a convergent q comparable to sqrt(N/h). The error is O(sqrt(Nh)+1)=o(Nh). The rectangle counts prove the law, including uniformity over shell placement. The same argument, on each residue sublattice with step M, gives joint uniformity with the marked residues modulo any fixed M: the rescaled arc has width h/M and the number of eligible n-indices is N/M+O(1).

## Correct total but collapsed marks

On a subsequence of consecutive convergent denominators q,Q with Q/q→∞, write p/q for the first convergent and ε=qα−p. The standard continued-fraction estimate gives
```
1/(Q+q) < |ε| < 1/Q.
```
Take h=1/sqrt(qQ), so hQ→∞ but hq→0. Choose n₀ nearest uQ, for any fixed 0<u<1. Choose T=aQ+O(b), with T/b mod 1 the center of the desired arc shifted by h/2, so the arc is centered at n₀α modulo 1. This choice is always possible by varying T over a length-b interval. The rotation model now has N=Q+O(1).

Write nα modulo one as its q-mesh point np/q plus the signed shift nε/q. Up to O(1) boundary indices, every trajectory from a fixed mesh point lies in its oriented cell of length 1/q. The arc centered at n₀α is in the interior of one cell, separated from its ends by ≫_u 1/q: the fractional position in that cell is asymptotic to u in the direction of ε. Even the O(1) possible extra indices past Q extend cells by at most O(1/(qQ)). No other mesh cell hits the arc. Therefore the arc hits exactly one progression n≡n₀ mod q, and that progression scans it in steps of |ε|. There are h/|ε|+O(1) hits, asymptotic to hQ=ℓT/(ab), with uniform scaled depth. All hitting n satisfy n=n₀+O(hqQ), so an/T→u uniformly among the hits. This disproves the fully mesoscopic law when the partial quotients are unbounded. In contrast, the unmarked total count at N=Q+O(1) already follows from mesh comparison at the *new* denominator Q; the mark depends on the *old* denominator q.

The companion integer m decreases by p each time n increases by q through the hitting progression: the normalized sum changes only by ε. This identifies an affine progression in the direction (q,−p), rather than just a marginal bias in n. Since gcd(p,q)=1, its image modulo M has exactly M points and is asymptotically uniform on those points (there are hQ+O(o(hQ)) consecutive hits). Its total variation distance from uniform on the whole M² register tends to 1−1/M, even when the actual affine line changes with Q. The width criterion still counts mathematical wheel phases, not prime runs or leading-wall failures.
