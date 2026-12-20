# A purely quartic shifted-prime trade that reverses with the background

The [purely cubic trades](https://github.com/eliottcassidy2000/math/blob/10d49251ea1b6b7d3f6f49d09a4f226c7ba7c8bc/research/hadamard-gilbreath-crt-pure-cubic-prime-trades.md) have a quartic analogue that gives an actual shifted-prime background reversal, rather than just the [rational fixture](https://github.com/eliottcassidy2000/math/blob/af72fb4b126eb4b7af4f85f16fde309be65f9c31/research/heraclitus-gilbreath-crossed-triple-background-reversal.md).

Use weights proportional to A=(1,8,10,17), B=(2,5,13,16). Both are symmetric about 9, with squared offset sums equal because 1²+8²=4²+7². The first three power sums are 36, 454, 6426 on either side. The products differ: 1360 and 2080.

Set L=17680, k=1689772 and use primes 27+kL/w for the eight listed w. In the above order they are:
```
29875168987, 3734396147, 2987516923, 1757362907
14937584507, 5975033819, 2298089947, 1867198087
```
Trial division through each square root verifies all eight. Their shifted reciprocal weights are w/(kL). Thus e₁,e₂,e₃ agree exactly and Δe₄=e₄(B)−e₄(A)=720/(kL)^4 is positive.

For any common background with product reads Y_j=∏(1−jx), the signed score difference B minus A is exactly
```
Δe₄ (4Y₁ − 64Y₂ + 256Y₄).
```
There are finite backgrounds of genuine available shifted primes making this positive and others making it negative, with total mass in the crossover box (log 2, log 3). To see this, take background mass approaching T=−log s using finite prime sets beyond increasingly large cutoffs. The shifted reciprocal prime series diverges and every summand tends to zero, so summing until a target mass is crossed gives the approximation from above. The sum of squares tends to zero, so Y_j approaches s^j for j=1,2,4. With s=49/100 the limiting coefficient is positive and with s=7/20 it is negative. Both masses, including the tiny common trade mass, lie strictly inside the box. Consequently a finite prime background on either side exists; no prime-tuple conjecture is needed.

This is a reversal between finite selected prime banks with identical mass and first three moments. It does not assert that either bank is maximizing or that the selected primes are consecutive.
