# Positive Pollock identities for cubes and the exact FCC prime shell

This develops the [Clebsch/Pell cube construction](hadamard-pollock-clebsch-prime-power-rigidity-and-pell-cubes.md) and the [rhombic dodecahedron/truncated octahedron parity lattice](hadamard-cubic-parity-solids-tournament-balanced-fibres.md). Write F(x)=(x³−x)/6, so F(x)>0 for integral x≥2. The identities do not prove the full five-tetrahedron or seven-octahedron conjectures.

## 1. A positive five-term atlas on more than 90 percent of cube roots

For n=ds+r, put x_i=A_i s+B_i. The four coefficient tests are

```
Σ A_i³              = 6d³
Σ A_i² B_i          = 6d²r
Σ A_i(3 B_i²−1)      = 18dr²
Σ (B_i³−B_i)         = 6r³
```

All tests are exact and sufficient. In particular a search of slopes does not require a search in a growing range of constants: if β_i=B_i−A_i r/d, the quadratic identity is Σ A_i β_i²=Σ A_i/3. For A_i>0 this gives |β_i|≤sqrt(Σ A_j/(3A_i)). Pair-sum lookup on cubic coefficients and then this bounded box give the following explicit atlas:

```
d  r   A                   B
3  1  1,1,2,3,5  0,0,1,0,2
3  2  1,1,2,3,5  1,1,1,3,3
4  2  2,2,3,5,6  0,0,1,3,3
9  0  1,3,5,5,16  0,0,-1,1,0
11  4  1,1,5,10,19  1,1,3,3,7
11  7  1,1,5,10,19  0,0,2,7,12
17  0  1,1,3,24,25  -3,3,0,0,0
17  8  1,4,6,13,30  1,1,2,7,14
17  9  1,4,6,13,30  0,3,4,6,16
17  5  7,7,10,23,25  2,2,3,6,8
17  12  7,7,10,23,25  5,5,7,17,17
57  15  21,62,73,78,0  6,16,20,20,1
57  42  21,62,73,78,0  15,46,53,58,1
```

All the displayed positive-slope summands are positive for s≥5. In the last two rows A_5=0, B_5=1, so F(x_5)=0 and those are actually four positive tetrahedral terms. In particular every cube with prime root p>3 is covered using the first two rows alone; the small prime cubes 8=4+4 and 27=20+4+1+1+1 are also covered.

For density it suffices to use d=3,4,9,11,17. Roots not divisible by 3, or divisible by 9, or congruent to 2 mod 4, form a set of density 5/6. Add two classes mod 11 and five mod 17, independent of the first conditions under CRT. The remaining fraction is (1/6)(9/11)(12/17)=18/187. Thus at least **169/187 of cube roots** fall in proven positive five-term families, apart from finitely many small roots, without using the extra mod-57 rows. This is a density of *cube roots*, not of all targets.

The simple mod-9 rung is
```
(9s)^3 = F(s)+F(3s)+F(5s−1)+F(5s+1)+F(16s).
```
Here the two translated copies balance the linear coefficient without requiring the target to share the arithmetic center of the terms.

## 2. The marked cube shell is FCC, not the BCC overlap

Pin one index t. For the other four indices with arithmetic average m∈Z use the parity-tetrahedron coordinates

```
m+( X+Y+Z)/2,  m+( X−Y−Z)/2,
m+(−X+Y−Z)/2,  m+(−X−Y+Z)/2.
```

The coordinates are integers precisely when X,Y,Z are integers with X+Y+Z even, the FCC lattice in the common cubic scale. The BCC lattice has all three parities equal, and intersects this marked chart only in the all-even cubic sublattice. Thus the rhombic dodecahedron chart carries three additional residue cosets that the truncated-octahedron chart cannot replace. Summing the four cubic polynomials gives the exact equality

```
2(N−4F(m)−F(t)) = m(X²+Y²+Z²)+XYZ.
```

Switching to the opposite sign tetrahedron flips precisely the interaction XYZ. The norm alone loses that term; it is not a square-sum identity away from a zero coordinate.

For target p³ with prime p>3, pin t=m=p. The equation becomes m(X²+Y²+Z²)+XYZ=p(p²+5)/3. Thus p divides one coordinate. Positivity bounds each absolute coordinate by 2p−2, since for example X is the first pair sum minus 2p. A nonzero divisible coordinate would have to be ±p. After dividing by p, its square alone contributes p² and the other quadratic form is Y²+Z²±YZ≥0. This is greater than the target (p²+5)/3. So the divisible coordinate is zero.

The two nonzero squared coordinates must be **odd** since their squares sum to (p²+5)/3≡2 mod 8. With Z=0 set u=(X+Y)/2 and v=(X−Y)/2, the quarter-turn Pythagorean change of coordinates. The exact remaining criterion is
```
u²+v²=(p²+5)/6.
```
Conversely every such pair gives the four indices p±u,p±v and the fixed p, all ≥2 for p≥5 because sqrt((p²+5)/6)≤p−2. For p=19, u=5,v=6 gives the Pythagorean triple (11,60,61) and Pollock indices 13,14,19,24,25. The chart fails for infinitely many prime roots: p≡2 mod 27 implies v_3((p²+5)/6)=1, impossible for a sum of two integer squares; Dirichlet supplies infinitely many such primes. The affine atlas already represents **all** those prime cubes via different centers. Hence this is a failure of a location constraint, not a failure of Pollock.

## 3. A limitation of the same method on octahedral numbers

For O(x)=(2x³+x)/3, the derivative is strictly positive at every real x. No fixed finite collection of affine indices with nonnegative slopes and at least one positive slope can have sum exactly n³ on an infinite arithmetic progression: polynomial equality would force the derivative at n=0 to vanish, whereas every nonconstant term contributes a strictly positive derivative there. The tetrahedral derivative can have either sign and is what makes the affine coefficient cancellation possible. This does not preclude octahedral representations with nonaffine choices. [Brady's theorem](https://arxiv.org/abs/1509.04316) proves seven positive octahedral terms above exp(10^7); the remaining global conjecture is not settled by the solid lattice calculation.
