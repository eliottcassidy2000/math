# One new gap, one boundary cell: exact exterior staircase reduction

The [opposite-slope finite prime observation](https://github.com/eliottcassidy2000/math/commit/5a134146f325553c2c150c6b02e45236ee1e2a34) suggests that a height at least 2 is confined to 3t≤i, where t is difference depth and i is the zero-based start of the half-gap window. No claim of an infinite prime bound is made here. The exact result is that checking this whole exterior is equivalent to checking **one curried cell per appended half-gap**, and no member of that boundary family can be omitted for general integer tapes.

## Boundary theorem

Let X(t,i) be the absolute-difference triangle of any nonnegative integer tape. For integers p≥0, q>0 and R≥1 write w=q t−p i, and consider the exterior w≥R. The parents of X(t,i) have weights w−q and w−q−p. Since {0,1} is closed under absolute differences, the full exterior is binary if and only if every cell of the boundary band

```
R ≤ w ≤ R+p+q−1
```

is binary. Indeed, off the band both parents have weight at least R and smaller depth. The argument also applies in any finite triangle cut off by the right endpoint: both parents remain inside it.

Set j=i+t, the last top index of the cell. Then w=(p+q)t−p j. At each right endpoint j≥ceil(R/q) exactly one cell lies in the band, namely
```
t(j) = ceil((p j + R)/(p+q)),   i(j) = j − t(j).
```
For smaller j there is no exterior cell. In particular the conjectural safe exterior 3t>i is equivalent to checking the single address
```
t(j)=ceil((j+1)/4),   i(j)=j−t(j)   (j≥1).
```
These are four interleaved boundary tracks, not one of the two geometrical diagonals in isolation. This stronger conjecture would keep the left edge clear at every positive depth; the initial half-gap at index 0 is 1.

## Sharpness and procedural inverse

Scale a binary input tape by 2. Its difference triangle is exactly twice the Pascal/XOR triangle. At the unique boundary cell assigned to j, the coefficient of top bit j is one: it is the rightmost binomial coefficient. All other bits used have smaller indices. Thus, holding the initial ceil(R/q) bits fixed, the transform from successive input bits to the interleaved band bits is bijective, for each finite prefix and consistently on the one-sided infinite tape. Any prescribed sequence of boundary violations can therefore be realized by a tape using only 0 and 2. In particular any omitted boundary cell can be the only orange cell **on the boundary band**. This does not say it is the only orange cell in the exterior.

For actual integer heights, the [curried append bands](https://github.com/eliottcassidy2000/math/commit/da28981f4c4b700a9f012e730c503d81290066eb) give an even simpler existence lift, without a bounded top alphabet. Fix all entries before j. The map of the new height u to the boundary output is a composition of x↦|x−c| with the fixed nonnegative flank heights c. For an arbitrary target a≥0 choose u=a+Σc. This stays on the positive branch of every fold and gives exactly a. Therefore the boundary coordinates are surjective even for arbitrary nonnegative target heights. Prime gaps do not have this freedom: any successful proof must show that the actual next prime gap belongs to the binary output preimage at this **one** address at each j.

## Scope

This reduces the proposed stronger prime claim, not the number-theoretic proof of it. It complements the [parity-toll obstruction and exact sign sidecar](https://github.com/eliottcassidy2000/math/blob/13b56928ffe2a0d6a1ac3cdddaf9809e5eb81158/research/gilbreath-staircase-sign-precision-and-first-wall-slack.md): closure tells which boundary to test, while comparison marks or curried inverse bands tell what must be tested arithmetically. The exact binary triangular inversion is a cellular-automaton address transform; it neither proves Turing universality nor identifies the dynamics with Collatz.