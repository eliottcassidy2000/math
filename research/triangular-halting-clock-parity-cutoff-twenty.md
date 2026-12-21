# The exact triangular-clock parity law already holds from depth 20

The [exact two-rail local-model formula](https://github.com/eliottcassidy2000/math/blob/e9d5fc2cd384ee4b145ab432430a8307c3707fb4/research/triangular-halting-clock-exact-parity-local-model-order.md) holds for **every L≥20**, without an unspecified presentation cutoff. This replaces [Euler's conservative effective threshold](https://github.com/eliottcassidy2000/math/blob/1caa710124ba0bc92a78dca58c08be1c94326fa9/research/euler-triangular-local-model-explicit-parity-cutoff.md). No assertion of minimal onset is made.

## A marked presentation inside depth 20

Use a,b for the two supplied marks, and define the pure rotation T=ababa b^(-2), reflection R=b³, triangular rotation B=b^(-2), and unit translation U=T^(-1)a. They satisfy a=TU, b=RB. Impose the dihedral relations R²=1, RTR^(-1)T=1, the triangular relations B³=1, [U,BUB^(-1)]=1, and U(BUB^(-1))(B²UB^(-2))=1, and the four cross commutators of T,R with U,B. The triangular relations present Z²⋊C₃: the third translated letter is determined by the product of the first two, and rotating the commuting pair gives the full translation commutation. Thus the displayed relations present the product on a,b: in the presented group the indicated images define a surjection from the product onto the supplied marks, and the reverse map is valid because every displayed relation holds in the product. After freely reducing in a,b their lengths in order are
```
6, 20;   6, 20, 16;   14, 14, 16, 0.
```
So throughout L≥20, every finite marked model is an actual quotient of the *nonhalting* seed.

## The optimizer lives in just a two-by-three rectangle

Retain the notation m,h,y with ideal norm (3h²+(h−2y)²)/4. A quotient preserving depth L must have m≥L−5 and even-ceiling(h)+6>L, by the pure rotation and the six-step pure lattice witness. Thus h≥L−5 at even L and ≥L−6 at odd L. These imply the separated factor order 6m·N(I) in this range: the rotation order is >2 and h≥14 prevents the triangular commutator at length at most that of its short fixed witness from vanishing.

Use the known proposed candidates:
```
L even: m=L−5, h=L−4, |h−2y|=2;
L odd:  m=L−3, h=L−6, |h−2y|=3.
```
Here is a direct admissibility check for L≥20. Any nonunit multiple of the ideal generator has hexagonal length at least 3h/2>L. For the generator and its unit multiples, the two-step coefficient list is {y,h−y,h} for |d| with costs {2h−y,h+y,h}; none is an allowed nonzero multiple of m, and none is zero. Zero b-steps cannot reach an interior ideal direction. At four b-steps the central choices give pure lattice length h+|h−2y|+4 and mixed length h+|m−h|+4; both exceed L. The alternatives with coefficient shift outside [−h,0] cost even more: y,h−y≥6, |m−h|≤3, so the shift is at least three past the nearer end and F(s)≥h+min(y,h−y)+9. No |d|≥2m can enter depth L. Six or more b-steps give at least m+6 in the mixed case and even-ceiling(h)+6 in the pure case, both >L. This checks both candidates without an asymptotic assumption.

Now bound competitors by those orders. For even L, the lower h bound gives m≤L−3+7/[3(L−5)] and the lower m bound gives h²≤(L−4)²+4/3. Thus m∈{L−5,L−4,L−3} and h∈{L−5,L−4}. For odd L set z=L−6. The corresponding bounds are m≤(L−3)(1+3/z²) and h²≤(z+1)²+8/(z+1), so the same three m values are possible and h∈{L−6,L−5}. At the smaller h, the imbalance bound for even L is (h−2y)²≤6L−23; for odd L it is ≤6z+3+24/(z+1). These bounds give y,h−y≥3 throughout this range. At larger h the bounds give a still smaller imbalance (≤2 even, zero odd). Therefore the four-step *constructed* witness of length h+|m−h|+4 is available for every remaining competitor; the central shift −y±(m−h) lies in [−h,0]. No exhaustive exclusion of other word types is needed for the lower bound on competitors.

- Odd L: h=L−5 forces a balanced even generator and a pure lattice relation of length h+4≤L. At h=L−6 the four-step mixed word rules out m≤L−4. Thus m=L−3, and the pure lattice test requires imbalance at least 3.
- Even L: at h=L−4, m=h gives the two-step shortcut; m=L−3 already costs more even with zero imbalance; hence m=L−5 and pure lattice forces imbalance at least 2. At h=L−5, the mixed tests force m=L−3 and imbalance at least 3. That latter model costs 3L+12 more than the former (after restoring the common factor 3/2).

This proves the claimed explicit cutoff. The proof makes presentation depth, mixed-relator depth, and the balanced lattice budget all pass through one marked pair of generators instead of separate coarse cutoffs.
