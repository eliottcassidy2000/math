# Reflection-resolved circular Gilbreath clocks

Circular pass 077 (000035 manifest only; independent binary cellular-automaton mathematics, source methods excluded).

Let n be odd, S cyclic shift on F2^n, T=I+S, and R reversal on the named axis (j -> -j). Restrict to the even-parity subspace W, where T is invertible. Spatial period d means least positive S^d x=x; temporal e means least positive T^e x=x. A reflection-marked state has R S^a x=x for some a modulo n. This is the circular parity difference model, not the integer absolute-difference prime tape.

**Transport.** R T R=S^-1 T, hence T transports a reflection axis by one unit (in the parameter of S^a R). If spatial period is d, a word with a reflection has exactly one axis modulo d: two reflections compose to a shift. Its entire temporal orbit has reflection symmetry and e is divisible by d, since returning to the original state returns the unique axis. Each of the d axes occurs equally often. The set of words without any reflection is invariant too.

**Exact gcd and orbit census.** For positive d|n and e define h=gcd(d,e), Q_h=(X^h-1)/(X-1) in F2[X], and
D(d,e)=deg gcd(Q_h,(1+X)^e-1).
The count of words fixed by the specified R axis, S^d and T^e is exactly F(d,e)=2^(D(d,e)/2).

Proof: if R x=x and T^e x=x, then x=R T^e x=S^-e x, so we can replace d by h. Repeating the h-block to n preserves parity because n/h is odd. On even-parity h-blocks, Fourier coordinates over an algebraic closure are indexed by nontrivial hth roots; the two restrictions leave exactly the roots in the gcd. Since h|e, taking inverse roots preserves the set: (1+z^-1)^e=z^-e(1+z)^e=(1+z)^e. No nontrivial root equals its own inverse in an odd cycle. Reversal swaps the coordinates of each inverse pair, giving one invariant dimension per pair. Scalar extension preserves rank and hence the claimed binary dimension.
The number P(d,e) of fixed-axis words with *exact* spatial and temporal periods is double divisor inversion of F(d,e):
P(d,e)=sum_(a|d,b|e) mu(d/a) mu(e/b) F(a,b).
For d>1 every word of exact pair in this count has one axis modulo d, so the number of temporal cycles with a reflection is d P(d,e)/e. The zero word separately has d=e=1 and one cycle. No assumption of primality is needed.

**Fermat/Mersenne comparison.** For n=2^h+1, T^(2^h-1)=S^-1 on W, so every e is divisible by d, and all the reflection restrictions are exactly half-dimensional on the simultaneous clock kernels. For prime n=17, the only nonzero fixed-axis words are 15 at e=85 and 240 at e=255: exactly 3 and 16 temporal cycles with a reflection. For n=257, the four possible nonzero reflection-resolved periods and cycle counts are:
| e | joint kernel dimension | exact fixed-axis words | reflected cycles |
|---:|---:|---:|---:|
|4369|16|255|15|
|13107|64|4294967040|84215040|
|21845|96|281474976710400|3311470314240|
|65535|256|340282366920938463463374325952496533760|1334440654591915542993624807656849152|

For the Mersenne n=2047=23*89, T^2047=I. Direct polynomial gcd gives zero dimension for all four pairs d,e in {23,89}, since the h=1 cases are empty and the same-prime gcds vanish. Thus any nonzero reflection-marked word has full temporal period 2047 irrespective of whether spatial period is 23,89,2047. (For spatial 2047 this also follows immediately from axis transport.) The fixed-axis exact counts are 2^11-1, 2^44-1, and 2^1023-2^44-2^11+1. Reflected cycle counts are respectively 23, 764877654105, and 2^1023-2^44-2^11+1. A word with full spatial period but short temporal period is necessarily asymmetric. This is a genuine symmetry filtering principle, not a claim that every full-period word has a reflection.

Replay: compute gcds by binary polynomial Euclidean algorithm, modular exponentiation of X+1 modulo Q_d, and divisor subtraction. Independent direct enumeration of fixed-axis even-parity states at widths 3,5,9,15,17 produced exact-pair counts (3,3):1 at 3; (5,15):3 at 5; (3,3):1,(9,63):14 at 9; (3,3):1,(5,15):3,(15,15):123 at 15; (17,85):15,(17,255):240 at 17. Compare purely algebraic sources [root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md), [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), [three planar tilings, five solids](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md): the common move is retain the named involution and its motion, not just count its fixed points at a single time. No conclusion about exactly five Fermat primes.
