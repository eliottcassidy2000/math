# Four-prime Gilbreath hosts attain the quadratic exponent

For fixed Q, there is an admissible host of K marked shifts of span
```
K² exp(O_Q(sqrt(log K)))
```
such that every four-point selection has six positive, distinct half-gap board entries, all divisible by Q. This matches the exponent of the [quadratic lower bound](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md), up to a subpower factor, improving the previous cubic-logarithmic upper bound. It uses the [carry-free three-point sphere](https://github.com/eliottcassidy2000/math/blob/6760684ca4881fdfba8596d4f26cd9fb03d645c8/research/littlewood-gilbreath-three-prime-near-linear-sphere-host.md) as a second filter, not as a solution of the four-point equations by itself.

## The ten genuinely four-point relations

Write the top gaps as a,b,c. On a sign chamber, the six board forms are
```
a, b, c, d(b−a), e(c−b), g[e(c−b)−d(b−a)]
```
with d,e,g in {−1,1}. Add the zero form to test positivity along with distinctness. A difference with gap coefficients (u,v,w) has point coefficients (−u,u−v,v−w,w). In the following list normalize sign by making the first entry positive. The differences that use all four points give precisely:
```
(1,−1,−1,1), (1,−1,−2,2), (1,−2,2,−1), (1,−3,3,−1),
(1,−3,4,−2), (1,−4,4,−1), (1,−4,5,−2), (2,−2,−1,1),
(2,−4,3,−1), (2,−5,4,−1).
```
This can be reproduced by looping over the eight sign triples, taking all pair differences of the seven forms, and discarding coefficients with a zero slot. If instead all signs of the final absolute values are expanded independently, the extra vector (1,−1,1,−1) can appear; it is strictly negative on increasing point labels and hence irrelevant. Every coefficient vector sums to zero, with positive sum at most six. The product of the two positive and the two absolute negative coefficients is either a square or has squarefree part 6 or 10. In each square case the two coefficient multisets are equal.

## Parabola first, weighted sphere second

Take a prime p≡7 mod 120, sufficiently large. Both 6 and 10 are quadratic nonsquares in F_p by quadratic reciprocity. Choose S⊂[0,p/6) with |S|≥p exp(−O(sqrt(log p))) avoiding the finite weighted mean equations with weights (a−b,2b)/(a+b) for (a,b)=(2,1),(3,1),(4,1). The digit-sphere argument in the linked three-point proof gives exactly such a set. Avoidance also holds modulo p, since all involved integer sums differ by less than p.

Encode x∈S as h(x)=x+8p·(x² mod p), with canonical residues. Any forbidden relation in the encoded integers implies both the first and second moment equations modulo p. In fact the first coordinate has balanced total absolute signed contribution less than 8p, so it vanishes as an integer before comparing the second coordinates. The map is injective; distinct encoded points have distinct x modulo p.

For a relation on three variables, balancing two positive coefficients against a single negative one and comparing first and second moments forces the two same-side x-values equal (subtract the square of the first moment from total weight times the second). Two variables are simpler. For four variables let the positive weights be a,b and the absolute negative weights c,d, of common total W. The same calculation gives
```
ab(x_1−x_2)² = cd(x_3−x_4)².
```
When abcd is nonsquare this is impossible because all four positions are distinct modulo p. Otherwise the weight multisets match, so relabel the sides internally to put the same weights in the same slots. The two differences either agree or have opposite sign. In the first case equality of means forces the same points, impossible. In the opposite case both points are reflected about the common weighted mean. If the weights coincide this only swaps the two points. Otherwise put a>b and let x be the a-weighted point, y the b-weighted point. The a-weighted point on the other side is ((a−b)x+2by)/(a+b), forbidden in S. This covers all sign chambers, whether or not a chamber actually occurs.

## Translate to admissible prime shifts

The encoded set lies in [0,8p²). For fixed Q, average its translates against primes 1 mod 2Q in a comparable interval as in the three-point proof. The fixed-modulus prime number theorem supplies one translate containing ≫_Q |S|/log p such prime shifts. Choose p of order K exp(C sqrt(log K)) for a large enough fixed C, using the same theorem for primes 7 mod 120. Retain K shifts. Since they are primes greater than K, their shifts form an admissible tuple, and affine translation and scaling preserve all forbidden-equation exclusions. This also makes all half-gap board entries divisible by Q. Applying the [consecutive-prime subtuple theorem](https://arxiv.org/pdf/1311.7003#page=2) at an eligible host size gives recurring four-prime boards, not the leading Gilbreath boundary.

For a small replay, p=127 and S=(0,1,6,7,17,20) give a translate at t=135609 with Q=6. The resulting prime shifts are 1627309,1639513,1859197,2054233,2066293,2224801. All 15 four-point selections pass positivity, distinctness, and divisibility. The toy size is not a claim about the threshold of the subtuple theorem.

A larger actual prime-shift fixture uses p=3607, B=28856, Q=6 and t=226099828. In [0,floor(p/6)) greedily retain the next integer that does not complete a triple whose consecutive-gap ratio lies in {1,2,1/2,3/2,2/3}. This gives 41 parabola parameters; the translate has these 15 primes:
```
2721854797 2801843761 2882525713 2930658037 3005106529
3024843097 3065357377 3090288541 3169588897 3392243797
3479499421 3668564857 3809848381 3838236349 3896069533
```
Trial division certifies all 15, and direct enumeration checks every one of the 1,365 four-point boards. This complements the independent [near-quadratic host proof](https://github.com/eliottcassidy2000/math/blob/6e26a230ad4cfe2cf60160d85a17267ce8b32368/research/littlewood-gilbreath-four-prime-near-quadratic-parabola-host.md) with a translated prime pool and its exact quadruple count.
