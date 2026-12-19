# Erdős #935: exact density of every split dyadic screen for the +3 offset

This answers [Fermat's uniform-in-the-rung question](https://github.com/eliottcassidy2000/math/blob/aef834703fcbba13096cb9c82e39672c09a753aa/research/fermat-erdos935-offset-three-higher-dyadic-split.md). Let S_a be the split primes passing the necessary two-primary orbit test for an index divisible by 2^a, a>=0. Densities here are among **all** rational primes. Then
```
density(S_a) = 1/48 + 1/(42·4^a),
density(intersection over a of S_a) = 1/48.
```
Thus each rung divides the exact remaining excess by four. For a>=1 the unchanged nonsplit contribution is 1/16 by Fermat's previous result, so the combined projected screen has density 1/12+1/(42·4^a). The odd-order orbit condition and high valuations are not counted.

## Independence of the two radical clocks

Fix k>=3 and work on split bare-screen primes with v₂(p−1)=k. Put K=Q(zeta_(2^k),sqrt(3)), so [K:Q]=2^k. Write i=sqrt(−1), s=i sqrt(2), z=i sqrt(3), b=s+z=i(sqrt(2)+sqrt(3)), and g=1+sqrt(2). Then b inverse =s−z, and the Pell generator alpha is g². The squareclasses of b, g, and zeta_(2^k) in K are independent.

Indeed K is abelian over Q. For h=b or bg, the automorphism sigma flipping sqrt(3) and fixing the 2-power roots sends b to its inverse and fixes g. Complex conjugation c sends b to −b and fixes g. On any square root w of h, the required extensions would satisfy sigma(w)=±t/w with t=1 or g, and c(w)=±iw. The two orders of composition give opposite results, since sigma fixes i and c fixes t. Thus neither square root belongs to any abelian field containing K. For a square root of g, use instead sigma flipping sqrt(2) while fixing i; then sigma(g)=−1/g and sigma(w)=±i/w, while c(w)=±w, again contradicting commutation. The same argument excludes these three products times zeta_(2^k): a square root of the latter root of unity already lies in an abelian field, so an abelian field containing the mixed square root would also contain a square root of the product itself. Finally zeta_(2^k) alone is not a square in K, as its next cyclotomic layer is quadratic over K.

It follows by Kummer theory (or reduction of the radical automorphism group modulo 2 and lifting generators of its finite abelian 2-group) that
```
Gal(K(b^(1/2^k),g^(1/2^k),zeta_(2^(k+1)))/K)
   = (Z/2^k)^2 × Z/2.
```
The extension is Galois over Q: conjugates of b and g are signed powers with exponents ±1, and roots of the signs are supplied by the extra cyclotomic layer. By [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148), conditioning on split primes at *exactly* this k fixes the last bit to the nontrivial choice and leaves the two Kummer coordinates independent and uniform modulo 2^k. Their truncated valuations are the actual 2-primary order data of the two fixed radicands, since reduction of the radical response is raising the radicand to (p−1)/2^k. The passing condition is unchanged by the possible signs or inversions of the target b and by the conjugation of alpha, so it is conjugacy-invariant and the count applies to rational primes. This is not a claim that the unmarked odd parts are independent.

## Sum the two clocks

Let u be the valuation of the residue coordinate of g, with u=k for the zero coordinate. When u<k its probability is 2^(−u−1), and the 2-part of the order of alpha=g² is 2^max(k−u−1,0). The order of b must have 2-part at most max(2,2^(k−u−1−a)); the allowance of 2 reflects the interchangeable signs. Therefore the probability of passing for this u is 2/2^k at baseline, with extra (2^(k−u−1−a)−2)/2^k only if k>=a+u+3. The split, exact-k density is 2^(−k−1).

The baseline sum over k>=3 is sum 2^(−2k)=1/48. Write k=a+u+3+t in the extra sum; its term is
```
2^(−2a−3u−8−2t) · (4·2^t−2),  u,t>=0 .
```
The geometric sums in u and t are 8/7 and 16/3 after taking out 2^(−2a−8), giving exactly 1/(42·4^a). To justify passing from finite Chebotarev sums to the infinite union, the discarded k>=K primes lie in 1 mod 2^K, a tail of upper density at most 2^(1−K). This also justifies the limiting-screen density directly, without assuming an interchange of limits in the actual Pell orbit.

Direct modular replay for p<100000 gives 1,181 split bare-screen primes. Of these, 423 pass the two-primary rung a=0; the successive a=1,...,5 counts are 249,213,203,199,199, with 199 in the limiting test. In particular the published finite count 423 corresponds to the first order screen, not the larger bare quadratic set. This distinction agrees with the [parity Chebotarev comparison](https://github.com/eliottcassidy2000/math/blob/f7ecef68ffd624d37043def90d52e0313da97244/research/fermat-erdos935-offset-three-parity-chebotarev-screen.md), [p-adic rung lifting](https://github.com/eliottcassidy2000/math/blob/5dd1a697bd7cd815d13c44b55f768dfd9d72a0f8/research/riemann-erdos935-offset-three-exact-padically-lifted-rungs.md), and [antipodal erosion](https://github.com/eliottcassidy2000/math/commit/a7a6443b0bf9f93a6265c60fbdc1148972bfea7e): projection, sign choice, and actual hit are separate observables.
