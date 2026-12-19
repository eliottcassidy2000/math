# Non-paired Pollock cubes outside the affine atlas

Following the [centered prime-cube shell](hadamard-pollock-affine-cubes-and-fcc-prime-shell.md), the [local FCC image](shannon-pollock-fcc-hadamard-markoff-local-image.md), and the [98.26996% affine cube atlas](pollock-affine-cube-atlas-98-percent-and-four-term-rung.md). Write F(x)=(x³−x)/6. Keep the fifth shifted index fixed at the cube root m and the other four averaging m. These are positive integer constructions, not a proof of Pollock.

With FCC coordinates X,Y,Z (integer, even sum), the pinned equation is
```
3m(X²+Y²+Z²) + 3XYZ = m(m²+5).
```
On the shared FCC/BCC grid all three coordinates are even, so the left side is 0 mod 4 while the right side is 2 mod 4 whenever m is odd. Thus the shared grid can never realize these pinned odd cubes, even when 3 divides m. If m is a multiple of 3 then a paired solution XYZ=0 is also impossible: after cancelling m the equation would say 3(X²+Y²+Z²)=m²+5. If 3 does not divide the odd root, the paired test instead reduces to (m²+5)/6 being a sum of two squares as in the earlier note.

## A progression of Pell points missed by all the affine congruences

Set m=qk, Z=k, X−Y=r, L=X+Y. The equation becomes
```
(4q³−12q)k² − 3(2q+1)L² = 3(2q−1)r² − 20q .
```
Take q=3,r=13: 24k²−7L²=825. The seed (25,45) gives m=75 and the five distinct positive shifted indices (110,69,56,65,75). The exact sum is 75³=421875.

Iterate (k,L)→(337k+182L,624k+337L), the square of the Pell unit step (13k+7L,24k+13L). It preserves the norm, k and L odd, and (k,L)=(1,0) mod 3. All roots therefore have exactly one factor of 3, and all representations need the nonzero cubic interaction. For all iterates k≥25 and 1.8k≤L<1.9k, by the norm equation. For every noninitial iterate k>130, giving the strict ordering
```
(7k+L)/2 > 3k > (7k−L)/2 > (5k+13)/2 > (5k−13)/2 ≥ 2.
```
The seed is checked separately. Both paired and shared-lattice solutions are impossible at every root of this sequence, not just for the exhibited representation.

Root 75 belongs to none of the congruence classes of the pinned 98.26996% affine atlas above. The marked state (25,45) returns simultaneously in every atlas modulus after 3321770760 steps. The individual return lengths (modulus:steps) are:
```
3:1  4:2  9:3  11:5  14:7  17:8  25:3  26:2  33:5  37:19  41:20  43:22  49:49  51:8  54:3  57:9  59:5  67:34  71:36  74:19  89:44  97:49  107:53  109:55
```
The returns can be checked by iterating the state at each small modulus; take their least common multiple. Thus every 3321770760th step stays outside *all classes of that atlas*. This supplies infinitely many new roots, not a new positive-density increment. The period need not be the smallest for preserving atlas membership.

## A second family: exact obstruction frequency at 23

The original signed branch m=5k, Z=k, X−Y=3 gives the equation 40k²−3L²=13. With seed (43,157) and step M=[[241,66],[880,241]], the five shifted indices are (315,195,192,158,215) at m=215. The seed has paired norm (m²+5)/6=7705, with odd valuation at 23. All iterates are odd roots prime to 3, and the inequalities 2k+3<L<4k ensure five distinct positive indices thereafter.

The obstruction occurs much more often than just the return subsequence mod 23². On the three phases mod 23, k takes the values 20,2,1, and the numerator 25k²+5 vanishes only at phase 0. On phase 0, Q=M³ satisfies
```
Q ≡ I + 23·[[0,11],[1,0]] mod 23².
```
For a≥0, Q^(23^a)≡I+23^(a+1)·[[0,11],[1,0]] mod 23^(a+2), by binomial expansion. Thus each new base-23 digit of the phase-0 iteration index changes the next digit of k by 11L≡2 mod 23. The derivative 50k is nonzero mod 23. It follows inductively that on phase 0, the integers (25k²+5)/(6·23) visit each residue class mod 23^a once per period 23^a (as a residue the division by 6 is invertible). In particular exact valuation j≥1 at 23 has asymptotic frequency 22/(3·23^j) among all iteration indices. Summing over odd j gives **23/72** of the orbit certified non-paired by 23 alone. Other primes may exclude additional indices; this is not a density of natural cube roots. The earlier prime-root collapse and these composite families therefore give genuinely opposite roles for the signed product on the same fixed-center chart.
