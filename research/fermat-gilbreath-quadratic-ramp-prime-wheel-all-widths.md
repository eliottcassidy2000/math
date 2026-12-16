# A linear ramp repairs the prime wheel at quadratic peak

Start with [the weak right-boundary four-from-tip chamber](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md). Its full-rank frozen reference has minimum positive tape 1+f, where f=(0,…,0,1,P−2,A) has length P and A=(P−5)(P+2)/2. A constant shift preserves the signs but incurs a primorial cost. Allowing one slope instead gives prime-admissible templates at only linear additional peak.

For dyadic P=2^d, d>=3, consider the positive half-gap tapes a_i=b+ci+sf_i, where b,s>=1 and c>=0 are integers. The exact prime-admissible peak in this three-parameter family is:

| Width | Half-gap peak | (b,c,s) |
|---|---:|---|
| 8 | 30 | (15,0,1) |
| d even | A+P | (1,1,1) |
| d odd, d>=5 | A+3P | (3,3,1) |

This gives physical peak 230 at width 16 and 1110 at width 32. Width eight reproduces the [whole-chamber peak/span point (60,284)](https://github.com/eliottcassidy2000/math/blob/edab3326e34fae76e4fa3fc547273d665140b28a/research/gilbreath-right-midpoint-weak-prime-wheel-pareto-front.md). At higher widths the optimization is only over this family.

## Proof

The slope adds c to all first differences and vanishes from the second row on; scaling preserves signs and b disappears at the first row. Half-offset j has value bj+c·j(j−1)/2 for 0<=j<=P−3. At j=P−2,P−1,P add respectively s, s(P−1), s(P−4)(P+3)/2. The peak is b+c(P−1)+sA. Physical offsets are twice these, so only odd primes need checking.

For c=1 or 3 and p>=11, the quadratic part has image of size at most (p+1)/2 over F_p. Adding the three exceptions cannot fill the field. At 3, 5 and 7 it suffices to check the power-of-two residue cycles of lengths 2, 4 and 3 and the parity of d; the replay below covers the full joint period, and handles width eight separately.

Conversely, c=0 forces b divisible by every odd prime p<=P−2, since otherwise the first P−2 offsets fill F_p. Their primorial is >3P for P>=16: check 16 directly, and for P>=32 multiply 3·5·7 by a prime in (P/4,P/2) by [Bertrand's postulate](https://acta.bibl.u-szeged.hu/13396/). Thus c=0 cannot compete when P>=16. For even d the individual lower bounds b,c,s>=1 suffice. For odd d>=5, A>3P rules out s>=2 at the candidate peak. Now P=2 mod 3. For c=1 or 2 mod 3, all three b classes fill F_3 after adding the exceptions (six cases in replay). Hence c is a positive multiple of 3; then the initial offsets force 3|b too. At P=8, any peak below 30 forces s=1. For c=0 one needs 15|b; c=1 or 2 fails mod 3; c>=3 already exceeds 30. The attaining width-eight tape is (15,15,15,15,15,16,21,30).

```js
function occupied(P,b,c,s,p) {
  const U=new Set(), put=x=>U.add((x%p+p)%p);
  const poly=j=>b*j+c*j*(j-1)/2;
  for(let j=0;j<=Math.min(P-3,p-1);j++) put(poly(j));
  [1,P-1,(P-4)*(P+3)/2].forEach((v,i)=>put(poly(P-2+i)+s*v));
  return U.size;
}
for(let d=4;d<=15;d++) {
  const P=2**d, c=d%2 ? 3 : 1;
  for(const p of [3,5,7]) if(occupied(P,c,c,1,p)>=p) throw Error("wheel");
}
for(const [p,n] of [[3,2],[5,3],[7,6]])
  if(occupied(8,15,0,1,p)!==n) throw Error("width eight");
for(const c of [1,2]) for(let b=0;b<3;b++)
  if(occupied(8,b,c,1,3)!==3) throw Error("odd-depth lower bound");
```

An inverse-difference boundary constant, not another signed gate, buys the repair. This separates frozen rank, integer sign realization, and passing the prime wheel. Admissibility neither proves a prime translate nor excludes extra primes. Indeed, the [billion-range screen](https://github.com/eliottcassidy2000/math/blob/f4966c5faeae94230c114f80c44b755c82c12101/research/littlewood-gilbreath-midpoint-weak-prime-wheel-and-billion-screen.md) found neither weak midpoint orientation at width eight among actual consecutive primes.