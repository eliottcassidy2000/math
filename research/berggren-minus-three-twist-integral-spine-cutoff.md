# The globally soluble −3 orientation twist opens only the root on the integral Berggren spine

Use the [cross-ratio orientation chart](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md) with t=m/n, the reciprocal of the Farey address in the [four-port atlas](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md). The normalized orientation quartic is H=−Q where
```
Q(t)=3t^4−16t^3+30t²−32t+27.
```
The [local twist classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) proves everywhere local solubility for d=−3. It even has rational points. But fixing the parameter to a marked integral parent changes the question.

**Exact integral parameter theorem.** The only finite integers t for which the −3 twist has a rational point above t are −1,0,1,2,3. Therefore on the actual left Berggren spine n=1, m even and positive, only the root (m,n)=(2,1) lifts. In particular none of the later Fermat rungs t=2^(2^j), j≥1, lifts on this fixed twist. This is not a statement about a second primitive hypotenuse address, or about primality.

Indeed, put s=3t²−8t+4. The exact differences are
```
3Q(t)−s² = 2t²−32t+65,
3Q(t)−(s+1)² = −4t²−16t+56.
```
For t≥14 and t≤−7 the first is positive, the second negative, and s is positive. The quantity lies strictly between consecutive integer squares. For the remaining twenty integers −6≤t≤13, direct evaluation gives respectively positive roots 18,9,6,3,6 at t=−1,0,1,2,3; no other square occurs. Rational squares of integers are integer squares, so this proves the claimed classification. Infinity is a separate rational parameter and is not a triple on the spine.
```js
const Q=t=>3*t**4-16*t**3+30*t*t-32*t+27;
for(let t=-6;t<=13;t++){
 const y=Math.floor(Math.sqrt(3*Q(t)));
 if(y*y===3*Q(t))console.log(t,y);
}
```

## Varying the twist is different even on the same integral spine

Every even t supplies a rational point on d=−sqfree(Q(t)), with sqfree denoting the positive squarefree part. In fact infinitely many different such twists occur as t runs over the even integers, and any chosen finite set of good split primes can be forced into the squarefree part simultaneously. At a good split prime, Q has a simple root; lift to a class modulo p² on which Q has valuation exactly one. Impose all such classes together with t even by CRT. To make a genuinely new twist after any finite list, let S contain all its prime divisors and 2,3,5, and take M the product of S. For t a large multiple of 27M, Q(t)/27 is an integer congruent to 1 modulo M and exceeds one. Some new prime p divides it; at this good prime Q has a simple root and hence one can impose valuation one modulo p² in addition to all prescribed conditions. This proves infinitude with any fixed required good split-prime support. It does not imply infinitude on the sparse Fermat subsequence, and does not decide rational solubility of every locally soluble twist.

The distinction is between global existence on one genus-one curve, liftability over a specified parameter, and transferring a lift by changing the curve. It parallels the [Fermat edge-lattice mark](https://github.com/eliottcassidy2000/math/blob/b852ce965457c997eeb02e85f911f692abdc2861/research/berggren-tetrahedron-smith-and-fermat-rungs.md): the named rung must be kept before comparing arithmetic objects.
