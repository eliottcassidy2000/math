# Fixed third shifts can reverse the Armstrong wheel bias

The [two-slot law and complete-period average](https://github.com/eliottcassidy2000/math/blob/a854786f44d1b4dcb392c377dc59e7c29656f4df/research/armstrong-twin-wheel-octal-sign-and-exact-product.md) favor (n,n−2). Fix h≥6 divisible by 6 and let R(h) be the ratio of local products for (n,n+2,n+h) versus (n,n−2,n+h), in the primitive carry chart. Then R(h) exists, is positive, and satisfies
`1/log log(10+h) ≪ R(h) ≪ log log(10+h)`.
Both orders are attained. Set P_y=the product of primes from 5 to y, and h_+=2+m_+P_y, h_−=−2+m_−P_y, with m_±∈{2,4} chosen so 6 divides each h. Then R(h_+)∼C_+ log y and R(h_−)∼C_−/log y, for positive constants. By the [full-census transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/30aa4d5cc198615f26c705e0d475ad32c9640587/abstract-concepts/armstrong-fixed-wheel-full-census-to-primitive-transfer.md) the fixed-wheel ratios agree in both incidence populations. No result for actual prime triples follows.

**Proof.** Let N_p(z) count carry residues where n=z, and T_p=p²−N_p(0)−N_p(2)−N_p(−2). For p≥5, conic counts give N_p(±2)=p+O(1) and difference O(1); all local survival counts have size p²−O(p). They are positive: check the weight vector (8,7,4,4,2) at 5; for p≥7 use N_p(0)≤2p−2, N_p(±2)≤p+1 and N_p(z)≤2p. At 2 the ratio is 1 and at 3 it is 4/5. For p≥5:
- If h=2 mod p the two exclusions in the plus test coincide, giving ratio 1+N_p(2)/T_p=1+1/p+O(p^−2).
- If h=−2 mod p the minus test has the repetition, and the reciprocal ratio is 1+N_p(−2)/T_p=1+1/p+O(p^−2).
- Otherwise the two tests either both repeat the n-exclusion (h=0) or both subtract the same extra weight N_p(−h); the ratio is 1+O(p^−2) even at the exceptional carry value n=1.

Thus log R(h)=Σ_(p≥5,p|h−2)1/p−Σ_(p≥5,p|h+2)1/p+O(1) uniformly. Each sum is at most log log log(10+h)+O(1): split at log(10+h), use Mertens below the split and bound the number of prime divisors above it by log(h+2)/log log(10+h). To compute the extremal sequences, all primes from 5 to y give the same sign of collision. The exceptional tail has O(y/log y) prime factors, using log P_y=O(y), and the rest of the tail has summable squared-reciprocal logs. So the full ratio differs from the cutoff ratio by a factor 1+o(1). The favorable factors, after dividing by (1−1/p)^(-1), have an absolutely convergent positive product (and use the reciprocal on the minus sequence). [Mertens' formula](https://web.williams.edu/Mathematics/lg5/mertens.pdf) yields the two constants. Chebyshev gives log P_y comparable to y, verifying sharpness of the envelope in h.

At cutoff 199, the two finite-wheel ratios are about 3.12317 and 0.19907.
```js
for(const y of [5,11,23,47,97,199]){
 let product=1n,lo=.8,hi=.8;
 for(let p=5;p<=y;p+=2){
  if(Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(d=>p%d===0))continue;
  product*=BigInt(p);
  let n0=0,np=0,nm=0;
  for(let a=0;a<p;a++)for(let t=0;t<p;t++){
   const v=(a*a+(a*t+1)**2)%p;if(v===0)n0++;if(v===p-2)nm++;if(v===2)np++;
  }
  const joint=p*p-n0-np-nm;
  hi*=(joint+np)/joint; lo*=joint/(joint+nm);
 }
 const hp=2n+product*(product%3n===1n?4n:2n),hm=-2n+product*(product%3n===1n?2n:4n);
 if(hp%6n||hm%6n)throw Error('CRT');
 console.log(y,hp.toString().length,hm.toString().length,hi,lo)
}
```
