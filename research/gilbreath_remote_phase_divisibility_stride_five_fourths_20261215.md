# Remote integral phases force inverse drift at most five-fourths of the width

For the strict mixed q-periodic, flat nonzero first-half-gap residue model, the new all-template bound is
```
        t ≤ q² − (0.64390410349…) q^(3/2) + O(q log q),
        coefficient = 1/sqrt(3/2 + 9/π²).
```
Here t counts input primes or, equivalently for the upper bound, nonzero residues before the first zero; no prime realization is assumed. The new ingredient is remote **integral divisibility**, not a larger fixed stencil. A logarithmic seam can saturate 3/2 as in the [local construction](https://github.com/eliottcassidy2000/each-problem/blob/88c56feada72c7d5d5f13af82db77fa316314ece/gilbreath/zero-drift-seam-local-window-sharpness-logarithmic-radius.md), yet a competitive global window cannot.

## From the short seam to the full ordinary integers 1 through W

Let n=q−1−floor(t/q), W=n+1, and let D be the least positive magnitude of either sign of (2C)^−1, C the nonzero sign sum. Assume W≥6 and q>2W²+20W. Other asymptotic cases are addressed below. The [two-sided seam](https://github.com/eliottcassidy2000/math/blob/135c47ca48c64dd85b3656011bb11f706ab5c615/research/gilbreath-zero-drift-seam-periodic-sign-bound.md) gives D≤3W/2. We prove **D≤5W/4**.

Index at the exceptional phase, z=0. Transport zero-block labels around the wrap using K_(z+q)=K_z−1 before reducing; on −2≤z≤W there is at most one wrap, so the adjusted ordinary labels fit in an integer window of width W. Translate the window to [0,W], absorbing a linear term in the phase recurrence. Define x_z=−z K_z as an actual integer for z≠0 and represent the exceptional value by X as below. The normalized recurrence for these values has second differences ±2D modulo q.

Suppose D>5W/4. The same exceptional value on both sides of zero forces the two steps K_−1−K_−2 and K₂−K₁ to be equal: otherwise their difference is ±2D, outside [−2W,2W]. Reflect the height window and all recurrence signs if needed to make the common step −u, 0≤u≤W. Write
```
 K_−2=A+u, K_−1=A, K₁=B+u, K₂=B,     0≤A,B≤W−u.
```
The middle equation from the seam proof forces A−B=2D−3u. In detail, writing X=−2u+ε2D from either outer equation gives A−B−u+4u=2D(2ε+ε′) from the middle equation. The multipliers −3,−1,3 are impossible by the width and D>5W/4; only 1 can occur, and it forces ε=+1. All these small congruences are equalities because q>30W. Hence
```
        X=2D−2u,         0<X≤W,       u≥D−W/2.
```

For positive phases up to W the recurrence is now an *integer* second-difference equation. For z≥1 its left side has magnitude ≤2(z+1)W, because −jW≤x_j≤0. For z≤W−2 adding the magnitude 2D still stays below q. At z=0 the seam already supplied the exact integer equality. There is no modular jump at any of these indices.

Put v=u−B−D. Through j=6 the only branches inside −jW≤x_j≤0 alternate and have values
```
             x_j = X + v j − D·[j odd].
```
Here is the small check. The opposite candidate at j=3 is u−3B>0, and at j=5 it is 3u−5B>0, since B≤W−u and u>3W/4. The opposite candidate at j=4 is 2u−4B−6D<−4W; at j=6 it is 4u−6B−8D<−6W. Thus divisibility j|x_j at j=3,4,6 implies
```
                         3|D,   4|X,   3|X .
```

**The remote obstruction.** For every positive j≤W with j|2D, the lifted second-difference rule gives x_j≡X+jv′ mod 2D for the actual initial slope v′=x₁−X. Since j|x_j, it follows that **j|X**. Consequently not all maximal prime-power factors of 2D can be ≤W, because then 2D|X although 0<X≤W<2D.

A prime-power factor greater than W has cofactor at most two because 2D≤3W. Thus D itself is a prime power, and 3|D forces D to be a power of three. But 2D/3≤W and divides 2D, so 2D/3|X. Since 2D/3>5W/6 and 0<X≤W, we must have X=2D/3, which is not divisible by four. Contradiction. The obstruction needs an ordinary phase as far away as an unknown prime power of size up to W; it neither assumes nor contradicts the logarithmic local completion.

A targeted finite check at W=6,…,160 finds 164736 candidate seam tuples for 5W/4<D≤3W/2. Exactly 1816 pass divisibility at phases 2,…,6; none pass gcd(2D,lcm(1,…,W))|X. This is a replay of the integer obstruction, not a substitution for the proof or a sieve on primes.

## Count turns in the smaller translate

Keep the [signed projective turn count](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md): q−5 legal triples partition into turns and straight triples; their turn rays sit in
```
               (D,D) + {(a,b): |a|,|b|,|a+b|≤W}.
```
After reflecting simultaneous signs, (a+D,b+D) identifies the phase, and replacing a nonzero vector by a proportional integer vector preserves that phase whenever its original difference coordinate is nonzero modulo q. The latter difference has absolute value at most 2W≪q. Ignore diagonal directions for an upper bound.

For vectors of gcd g≥2, write δ=1/(g−1) and rescale centered coordinates by W. A sufficient condition for the predecessor (g−1)/g times the vector to remain in the translate is
```
              a,b≥−1+δ/4,      a+b≥−1+3δ/2.
```
This follows by applying the side inequalities to the contraction with D/W≤5/4. Points with such a predecessor can all be discarded; the allowed integer multipliers on each directed ray are an interval, so at least its minimum survives. The area of the sufficient region inside the unit hexagon is 5/8 for g=2 and 3−2δ−7δ²/16 for g≥3. For the latter, let s=a+b. The slice has length s+2−δ/2 from s=−1+3δ/2 to δ/4, then 2−s to 1; at g=2 only the second slice is present from s=1/2.

Count primitive points in each rescaled polygon by Möbius inversion: for gcd g the leading term is its sufficient area times W²/(ζ(2)g²), with total error O(W log² W) after summing the uniform perimeter errors. Truncating g at O(W) costs O(W) in the area sum. Subtract from the 3W²+O(W) points in the translate. The surviving turn coefficient is at most
```
  3 − [ (5/8)/4 + Σ_(g≥3)(3−2/(g−1)−7/[16(g−1)²])/g² ]/ζ(2)
    = 1089/(32π²) − 9/8 = 2.32308653… .
```

For D>W/20 the straight-run debit in the projective-turn proof is O(W), so this branch has coefficient strictly below A=3/2+9/π². For 2≤D≤W/20, the primitive-ray estimate in the centered hexagon of width W+2D gives turn coefficient at most (9/π²)(11/10)² plus o(1), and straight triples contribute at most (3/4)W²+O(W); again the sum is strictly below A. The primitive density here is 1/ζ(2) on area 3(W+2D)², divided by two for opposite directions. At **D=1** the same estimate gives (9/π²)W²+O(W log W) turns, and at most (3/2)W²+O(W) straight triples. This is now the bottleneck.

Therefore q≤A W²+O(W log W). If q≤2W²+20W, the same conclusion is immediate since 2<A. For bounded W use the earlier elementary phase-turn bound q−5≤16n²+6n, or enlarge the absolute constant; there is no unhandled large modulus. Finally t<q²−qn and W=n+1. Inverting the quadratic bound gives the stated saving. It improves the [seam plus determinant-collision bound](https://github.com/eliottcassidy2000/math/blob/5a0d861e43caf8652a313998ac03cbe3076798d4/research/ramanujan_gilbreath_seam_and_finite_field_ray_collisions.md) without any collision estimate: the dominant regime moves from large D to D=1. A next improvement needs more than the present primitive-ray and straight-run debit in that regime.

**When D≠1.** The same branch comparison gives q≤(1089/(32π²)−9/8)W²+O(W log² W): the D≥2 small-stride coefficient above is also below 2.32308653…. The corresponding loss is 0.6560958740… times q^(3/2), up to O(q log² q). Thus it is enough to revisit just D=1 for any improvement to the uniform headline.
