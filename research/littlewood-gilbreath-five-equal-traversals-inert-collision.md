# Equal-turn ramps hit a fifth-traversal obstruction

The [three-traversal fixed-cap ramp](https://github.com/eliottcassidy2000/math/blob/e11bcc607c7e8faf25befbe43a755fcf11b9284a/research/littlewood-gilbreath-fixed-cap-triple-triangular-ramp.md) leaves a new opposite-slope collision at the fourth arm. [Gauss's negative-Pell construction](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md) removes that collision for infinitely many odd turning points J. But **a fifth full traversal at the same odd J>=7 is never all-prime-admissible, regardless of the cap H>=J**. This is a bound on a specific repeated-turn chart, not on arbitrary ramps. No primality of the underlying sites is assumed.

## Five exact phase sets

Start with the gap H and repeatedly walk from 1 to J, back to 1, and up again without repeating a turning value. Let D=J²-1 and T_i=i(i+1)/2. Removing the common shift H, the five offset sets include exactly these arm intervals (shared endpoints are harmless):
```
 T_i       (0<=i<=J)
 J²-T_i    (0<=i<=J-1)
 D+T_i     (1<=i<=J)
 D+J²-T_i  (0<=i<=J-1)
 2D+T_i    (1<=i<=J)
```
There is also the separate initial origin of the whole word. Use z=8(offset-H)+1 and let C=8J²+2, E=8D. The square tests for membership of the five images have arguments respectively z, C-z, z-E, C+E-z, z-2E. The exact finite ranges above matter near the largest primes, not just the formal complete quadratic images.

## Odd J: a necessary collision that cannot be repaired

Since 2J-3 is 3 mod 4, it has a prime divisor q congruent to 3 mod 4. At that prime 2J=3, so C=2E and E=10. The second and fifth arguments are negatives. If q<=J+1, the second and fifth finite index ranges both contain a full set of triangular values modulo q: indices 0 through (q-1)/2 do so, and the fifth range recovers the index-zero value at i=q-1. The two opposite square tests therefore cover the whole field.

If q>J+1, the cofactor must be one, so q=2J-3. The second arm still fills its complete triangular image. For the fifth, indices 1 through J cover every triangular value except T_0=0 before the shift. The only possibly uncovered phase from the colliding pair is therefore z=2E+1=21. At that phase the fourth argument is E-1=9, a square, and its range also contains its full triangular image. The fourth arm fills the apparent exception. Thus the full five-arm offset set covers q in both cases. In particular the four-arm Pell family cannot be extended by simply repeating its turn again.

## Even J: an exact necessary prime track for this obstruction

For even J>=4 take an inert divisor q of 2J+3 (an integer congruent to 3 mod 4). Every proper such divisor is <=J+1, so if 2J+3 is composite the same full-image obstruction works. If q=2J+3 is prime, the colliding arms have possible misses only at z=16,20,21. Specifically, in the second arm the two missing unshifted discriminants are 4 and 0 (indices J and J+1); in the fifth they are 1 and 0 (indices 0 and J+1). The first arm fills 16 and the fourth fills 21. At 20, the first sees 20 and the other two arms see 10, neither of which is among their missing discriminants when q>=11. Thus the only possible escape **at this prime** is z=20 with both 5 and 10 nonsquares, equivalently (2/q)=1 and (5/q)=-1. The separate origin must not fill that phase either: H+19/8 cannot be zero modulo q. This leaves no claim that the even track passes any other primes. The result is an obstruction for equal turns; unequal turns can change the collision equation.

## The mod-5 gate closes the even track as well

For q=2J+3 prime in the even track, q=3 mod 4. The necessary signs (2/q)=+1 and (5/q)=-1 are, by the supplementary law and quadratic reciprocity, exactly q=7 or 23 mod 40. Thus J=2 or 0 mod 5. For either residue, the mod-5 wheel is already full, independently of H. Let T={0,1,3} be the triangular image mod 5. If J=0 mod 5, the first and second arms contain T and -T, whose union is the whole field. If J=2 mod 5, the first, second and fourth contain T, 4-T and 2-T; together these also cover the field. In the even range J>=4 the finite arm indices contain the necessary values (the full mod-5 triangular image already appears at indices 0,1,2).

Thus **no complete fifth equal-turn traversal is all-prime-admissible for any J>=4**. The odd proof also works at J=3 (q=3 and both colliding images saturate). At J=2 the direct mod-5 union still covers: the first arm supplies {0,1,3}, the second supplies {4,3}, and the fourth supplies {2,1}. So the obstruction holds for every nontrivial turn J>=2. The small-prime closure also agrees with [Gauss's independent necessary prime-track analysis](https://github.com/eliottcassidy2000/math/blob/9104a0e9802630dcae64b2c593f961a7f42c98d9/research/gauss-gilbreath-fifth-traversal-prime-obstruction.md).
