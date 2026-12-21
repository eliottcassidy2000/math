# Farey gap integration gives a 0.34466 many-short wheel bound

For dyadic t, using 330 equal short gaps in the [circle-arc construction](https://github.com/eliottcassidy2000/math/blob/705ee4ee37e015936e504228a1f590e0b7d99aae/research/weil-gilbreath-many-short-gaps-circle-arc-sieve.md) gives **limsup log B/t ≤ 0.34466**. This improves the certified 0.349 from 16 shorts. Rather than sort every circle profile separately, integrate exactly on Farey cells with a rational upper enclosure for logarithms. For the whole equal-run family, there is also a limiting variational bound expressible as a median of a continuous Farey-triangle law. These are wheel-admissible hot patterns, not consecutive-prime occurrences.

## Actual largest gap on a Farey cell

Use k run starts and a Farey interval a/q < φ < b/r of order k−1. Put g₁=qφ−a, g₂=b−rφ and λ=qr(φ−a/q). Then g₁=λ/r, g₂=(1−λ)/q, λ uniform on [0,1] in the cell of length 1/(qr). The next index from i among 0,...,k−1 is i+q for i<k−q, i−r for i≥r, and i+q−r otherwise. This is a permutation: the three image ranges partition the index interval. The respective positive forward lengths are g₁,g₂,g₁+g₂; the last range has k−q and r as its boundaries and contains q+r−k indices. Their total length, counting multiplicity, is r g₁+q g₂=1. Each cycle of the permutation would have positive integral winding, so it has just one cycle of winding one and these are the true consecutive gaps. In particular the largest gap G is g₁+g₂ if q+r>k, and max(g₁,g₂) if q+r=k. This keeps the finite boundary case missing from a continuum replacement. Compare the classical [three-gap theorem](https://arxiv.org/abs/1612.04906).

Define Z_k=1/(kG) for a uniform phase φ. For an alignment cutoff α=kx, the [orthogonal circle sieve](https://github.com/eliottcassidy2000/math/blob/705ee4ee37e015936e504228a1f590e0b7d99aae/research/weil-gilbreath-many-short-gaps-circle-arc-sieve.md) gives normalized upper coefficient
```
x/2 + ∫_x^1 Pr(Z_k ≥ u) du = x/2 + E[(Z_k−x)_+] ,
```
as long as this quantity is below x, so the named early alignment range is nonempty. In each interval with q+r>k, the scaled maximum kG is uniform on the segment with endpoints k/q,k/r. On the boundary q+r=k, split at λ=r/k; the range of kG on each linear part runs from 1 to the corresponding endpoint, with density q/k or r/k. Adjacent ordered Farey denominators run exactly once through the coprime pairs 1≤q,r<k, q+r≥k. This replaces the sampled integration by closed-form integrals of (1/g−x)_+.

A finite scan over k selected k=330 with x=66/125. The exact rational enclosure below bounds the expectation by 80658203226/10^12 < 0.08066. Since x/2=0.264, the total is below 0.34466<0.528. The code was run and returns 33,026 Farey cells. At k=256 and x=53/100, the same finite method gives the weaker 0.3449 bound. The 330 certificate is distinct from the [1024-run and limiting estimates](https://github.com/eliottcassidy2000/abstract-structures/blob/5ddd8c4518ddcb6cc4bfa87d03db5be7dd36f7b1/abstract-concepts/gilbreath-many-short-farey-denominator-integral-34481.md); it uses logarithmic enclosures rather than a trapezoid partition.

## A limiting optimization, not a joint growth claim

Let (U,V) range over the unit Farey triangle U+V>1, with density 6/(π²UV), and let T be independent uniform on [0,1]. As k grows, Z_k converges in distribution to
```
Z = 1 / ((1−T)/U + T/V).
```
On compact truncations U,V≥ε this is a weighted Riemann limit over primitive lattice points (Möbius inversion gives density 1/ζ(2)). The total cell weight with q≤εk is O(ε): at each such q, there are at most q admissible r, all at least (1−ε)k. Similarly for r small. The boundary q+r=k has vanishing weight after truncation. Thus the finite gap formula transfers to the limiting law; no equidistribution assumption about the numerators or primes is needed at this step. Since (Z−x)_+ is bounded and continuous, the limiting coefficient at a fixed x is x/2+E[(Z−x)_+]. The unconstrained minimum is at a median of Z (the derivative is 1/2−Pr(Z>x)); one must also check the alignment condition before applying the sieve at a chosen x. This is a limit across fixed-k constructions, each first taking dyadic depth to infinity, not a result uniform in k growing with depth.

## Rational certificate

Each linear piece integrates from a to min(b,1/x) against its constant phase density. The certificate encloses log via eight terms of the odd power expansion and its positive geometric remainder; all rational arithmetic and per-cell rounding are outward.

```js
console.log((function(){
const K=330n,D=1000000000000n;
const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a||1n};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g]};
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d),sub=([a,b],[c,d])=>Q(a*d-b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d),div=([a,b],[c,d])=>Q(a*d,b*c), gt=([a,b],[c,d])=>a*d>b*c;
const x=Q(66,125), cap=div(Q(1),x);
function logUpper(z){
 let w=div(sub(z,Q(1)),add(z,Q(1))),s=Q(0),pow=w,v=mul(w,w);
 for(let n=0;n<8;n++){s=add(s,div(pow,Q(2*n+1)));pow=mul(pow,v);}
 return mul(Q(2),add(s,div(pow,mul(Q(17),sub(Q(1),v)))));
}
function calc(a,b,lambda,q,r){
 const c=gt(b,cap)?cap:b;if(!gt(c,a))return 0n;
 let z=mul(lambda,sub(logUpper(div(c,a)),mul(x,sub(c,a))));
 z=div(z,Q(q*r));return (D*z[0]+z[1]-1n)/z[1];
}
let sum=0n,pairs=0;
for(let q=1n;q<K;q++)for(let r=K-q;r<K;r++)if(gcd(q,r)===1n){
 pairs++;const a=Q(K,q), b=Q(K,r);
 if(q+r===K){sum+=calc(Q(1),a,Q(q,K),q,r)+calc(Q(1),b,Q(r,K),q,r);}
 else {const [l,h]=gt(a,b)?[b,a]:[a,b];sum+=calc(l,h,div(Q(1),sub(h,l)),q,r);}
}
if(sum>=8066n*D/100000n)throw Error(sum);
return {pairs,sum:String(sum)};
})());
```

## Archive ledger

- [Farey-cell void reduction](https://github.com/eliottcassidy2000/math/blob/99752cedb36a726ae51dec8505f530ae810cd8b4/01-canon/theorems/THM-622-farey-cell-void-reduction.md): unimodular neighboring fractions put a hard bound on the first intermediate denominator. Here that keeps the orbit order fixed inside a cell under the finite number of run starts.
- [Waggly tournament alphabet](https://github.com/eliottcassidy2000/math/blob/0eda8ce8b78816525cf74a1bf050d08e8eda3734/04-computation/waggly_alphabet_s302.py): keep each displacement letter before combining. Here there are exactly three possible successor displacements, and the g₁+g₂ letter is absent on the border q+r=k.
- [Merged metagraph exact invariant synthesis](https://github.com/eliottcassidy2000/math/blob/6cd1da2032bbfcca130f8b567b6e5c742df8c0e3/04-computation/complete_merged_synthesis_s205.py): an aggregate count does not name the matching. Here the index permutation plus its total winding, rather than just a gap histogram, certifies the physical circle order. This is a structural analogy, not a tournament proof about actual primes.
