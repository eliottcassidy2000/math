# Exact prime-power entrances in the directed ternary torus

[Nemenyi’s Fourier block and first-prime table](https://github.com/eliottcassidy2000/math/blob/3c2c10490b64c0075417015a57f49988e2935d4b/research/nemenyi-paley-ternary-torus-critical-prime-onsets.md) gives the individual primary factors in each dimension. The new result evaluates the first dimension for **every prime power**, and shows that the split-prime quotient delay has a nontrivial limiting distribution along the powers of a single prime.

Let p≠3, exponent a≥1, and count the first factor of order divisible by p^a in the rooted critical group of C₃^n with positive coordinate steps, or its quotient by the diagonal. For inert p≡2 mod 3 the first dimensions are p^a and 2p^a, with respectively 2 and binom(2p^a,p^a) factors of exact order p^a there.

For split p≡1 mod 3 use η=−ζ², norm N(x+yη)=x²+xy+y², and ρ=1+η. Choose the norm-p prime generator π corresponding to the chosen Z_p Fourier embedding. Rotate π^a and ρπ^a by units into the sector x,y≥0. If their coordinates are (u,v), (r,s), respectively, then the first dimensions and multiplicities are
```
torus    u+v    binom(u+v,u)
quotient r+s    binom(r+s,r).
```
At p=7 one may start with π=1+2η. Dimensions at a=1,2,3,4 are **3,8,19,55** upstairs and **5,13,37,94** downstairs. In particular the prime-power sequence does not continue the first-prime ratio 5/3 unchanged.

## Why no other lattice point ties

Over the unramified cubic-root extension the Fourier matrix is integral and invertible at p≠3. A character with x entries ζ and y entries ζ² has nonzero eigenvalue (1−ζ)(x+yη), where 1−ζ is a p-adic unit. The diagonal restriction is x+2y≡0 mod 3, equivalently x+yη divisible by ρ (η≡−1 mod ρ). At inert p, divisibility by p^a forces x and y to be multiples of p^a, and the diagonal condition forces the smallest nonzero admissible pair to be (p^a,p^a). At split p, divisibility in the chosen Fourier embedding is exactly membership in (π^a), or (ρπ^a) with the diagonal condition.

For every nonzero z=x+yη in the sector, |z|≤x+y≤2|z|/sqrt(3). An associate of an ideal generator rotates into the sector. A nonunit multiplier has norm at least 3 (the Eisenstein norm never equals 2), hence length at least sqrt(3) times that generator; it cannot attain as small a height as the unit rotation. The rotation is unique for these split-prime ideals because a boundary would make the generator a real integer up to a unit, but its valuations at the two conjugate primes differ. At the first dimension there are no 1-valued coordinates, so the binomial count is exact, and the p-valuation is exactly a. Only one prime generator is used for the fixed Fourier embedding; counting its conjugate separately there would double the split multiplicity.

## The delay is a rotation, not a fixed factor

Let θ be the angle of π^a modulo π/3, folded into [0,π/6]. Multiplication by ρ rotates by π/6 and scales lengths by sqrt(3), so the dimension ratio is
```
  2 / (1 + tan(θ)/sqrt(3)).
```
The argument of π modulo π/3 is irrational: otherwise a positive power of π/bar(π) is one, contradicting the distinct prime ideals. Its multiples are equidistributed by the geometric-sum criterion for irrational rotations. After folding, θ is uniform on [0,π/6]. The ratio thus has dense range [3/2,2], and for x in that interval its limiting fraction ≤x is
```
  1 − (6/π) atan(sqrt(3)(2/x−1)).
```
For inert p the ratio is always exactly two. Neither statement concerns the 3-primary part.

Exact arithmetic for the p=7 sample uses (x,y)(u,v)=(xu−yv,xv+yu+yv), rotates by multiplication by η, and sums the two sector coordinates. This is a theorem about the directed minority-torus family, not about the full Paley tournament or a Hodge or BSD statement.
