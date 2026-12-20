# Rule 118 seam necklaces: primitive counts by clock winding

[Euclid's time-three seam graph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule118-period-three-seams-golden-entropy.md), [Hadamard's Fibonacci code](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md), and [Cauchy's lifted-period law](https://github.com/eliottcassidy2000/math/blob/9ae48b1f178957b4ebe96d33b8d06979c198160f/research/cauchy-rule118-fibonacci-factor-and-exact-fibers.md) distinguish the binary labels from the time-phase mark. The winding is exponentially equidistributed on primitive Fibonacci necklaces: asymptotically **one third** keep their spatial period, splitting into three lifted necklaces; the other **two thirds** triple their period, merging the three time phases into one lifted necklace. Here a necklace is a spatial-translation orbit, not a quotient by time rotation.

## Exact count

Let (S(z)=z+z^3+z^4), write (u^3=1), and define
```
C_n(u) = sum_(1<=k<=n) (n/k) [z^n] S(z)^k u^k
         - 4 * 1_(4|n) u^(n/4).
P_n(u) = sum_(d|n) mu(n/d) C_d(u^(n/d)).
```
The first term counts rooted, uncolored closed parses with k advances: mark one route boundary, then exchange the k choices of marked boundary for the n choices of spatial root. The subtraction removes the all-dimer parses. There are four, not two, rooted versions when n is divisible by four: two alternating binary words times two parsings. Thus C counts precisely the rooted words that contain at least one monomer. Repeating a primitive word of length d multiplies its winding by n/d, so Möbius inversion with that substitution gives the primitive counts P. Write (P_{n,j}) for coefficient of (u^j) modulo (u^3-1). Then the number of Rule 118 spatial necklaces of least period n whose time period divides three is
```
3 P_(n,0)/n
+ 1_(3|n) (P_(n/3,1)+P_(n/3,2))/(n/3)
+ 1_(n=12) + 1_(n=1).
```
For winding zero a base necklace has three disjoint lifted spatial orbits. For nonzero winding, traversing one period permutes the three marks cyclically, giving only one necklace at triple the size. The term n=12 is the exceptional all-dimer orbit: its two parsings and three phases over each of the two spatial roots make one orbit of twelve. The n=1 extra term is the isolated zero history, which must not be confused with the nonzero seam over the all-monomer code.

## Equidistribution and check

At any cube root (u), the unsubtracted coefficient sequence is the sum of nth powers of the four roots of `lambda^4=u(lambda^3+lambda+1)`, by logarithmic differentiation of (1-uS(z)). For (u=1) the roots are the golden ratio phi, the other Fibonacci root, and ±i. For (u
e1) every root has modulus strictly below phi: the triangle inequality gives modulus at most phi, and equality forces the arguments of `lambda^3,lambda,1` to agree, hence lambda positive real and u=1, a contradiction. Removing all-dimer terms changes each coefficient by O(1). Removing proper-period words changes it by at most O(n phi^(n/2)), because the largest proper period is at most n/2. Fourier inversion on the three clock states now gives (P_{n,j}=phi^n/3+O(n r^n)) for a fixed (r<phi).

Independent forward replay of Rule 118 on every binary state of rings of widths 1–16 agrees with the primitive necklace counts
```
1,0,1,0,3,3,3,9,7,9,21,20,42,63,82,144
```
To replay, evolve each state three steps on the labeled ring, keep those which return, and keep only states whose shortest spatial rotation period equals the width; divide by width. The result concerns stationary time-three diagrams of Rule 118, not convergence of generic histories or a Rule 30 prize claim.
