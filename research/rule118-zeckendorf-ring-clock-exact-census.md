# Exact ring census for the three-phase Rule 118 Zeckendorf seam

[Hadamard's local Fibonacci factor](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md) labels the three advances by 0,100,1010 and distinguishes the two parsings of an all-B ring. This gives an exact length census and a sharp qualitative conclusion: among long labeled Fibonacci rings, the proportion admitting a nonzero seam tends to one third with exponentially small error. Merely comparing entropy would miss the factor of three.

Let f(z)=z+z^3+z^4, and let C_(n,r) count marked uncolored circular parses on n labeled sites whose number of advances is r modulo 3. A parse remembers its boundaries but no choice of initial time phase. Then
```
C_(n,r) = sum_(j>=1, j=r mod 3) (n/j) [z^n] f(z)^j .
```
Indeed mark one of the j boundaries and rotate it to the labeled starting site; counting the marked boundary by its spatial position gives exactly n times the ordered list of j advance lengths. This works also for periodic parses, because sites rather than rotation classes are marked.

For r=0 the number of distinct **binary words** with a nonzero colored seam is
```
 C_(n,0) - 2 [12 divides n].
```
A word with an A tile has exactly one parse, independently of its smaller period. An all-B ring occurs only at even n; it has two alternating binary words, each with two domino parsings when 4 divides n. Both parses have n/4 advances, so there is a double count of two binary words exactly when 12 divides n. Colors then give 3 C_(n,0) nonzero seam diagrams, since the double parses are distinct lifts. The isolated zero diagram, if counted, adds one diagram but is not a nonzero lift.

More explicitly for omega=exp(2 pi i/3) let
```
L_n(t) = n [z^n] (-log(1-t f(z))).
C_(n,r) = (1/3) sum_(j=0)^2 omega^(-rj) L_n(omega^j).
```
This makes finite counts a four-root calculation. At t=1 the factorization 1-f=(1-z-z²)(1+z²) yields
```
L_n(1) = phi^n + (-phi^(-1))^n + 2 cos(n pi/2).
```
The two twists have every reciprocal root of modulus strictly below phi. Indeed at |z|<=1/phi the triangle inequality precludes |f(z)|>=1 except on equality; equality forces the phases of z,z³,z⁴ identical, hence z is positive real and f(z)=1, not a nontrivial twist of 1. Let rho<phi bound the twisted reciprocal roots. Since the logarithmic coefficient is the sum of their n-th powers, the two twists contribute O(rho^n). Consequently the nonzero-lift fraction is 1/3+O((max(1,rho)/phi)^n), compared with the Fibonacci-ring count phi^n+(-phi^-1)^n. This concerns equilibrium seam coding, not the Rule 30 center prizes or the dynamical basin of Rule 118.
