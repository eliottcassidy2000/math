# Exact simplex metric fibers for cyclic tournaments of prime-cube size

The [single-packet reversal test](https://github.com/eliottcassidy2000/math/blob/77a9b3a3b2bbb4a101e1fde333176e3c36fbab29/research/circulant-tournament-single-packet-reversal-exact-prime-power-census.md) counts what happens when one cyclotomic packet is negated; the [metric inversion theorem](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md) shows that every ambiguity is a packet-sign change. At p³ these give a full classification, because two packet flips are equivalent to one and a global converse. A needed intersection calculation comes from orthogonality, not independent counting.

Let p be odd, n=p³. Define N=2^((p³−1)/2), the number of labelled cyclic sign charts, and
```
A = 2^((p²+p−2)/2)
B = 2^(p−1) · (Σ_{t=0}^p binom(p,t)^p)^((p−1)/2)
J = 2^(3(p−1)/2).
```
The numbers of metric fibers of each possible size are
```
size 8: J/8
size 4: (2A+B−3J)/4
size 2: (N−2A−B+2J)/2.
```
For p=3 these are respectively **1, 66, 3,960**, so the 8,192 marked tournaments give 4,027 distinct labelled distance arrays.

## Why the overlaps are exact

In fact all packets of a cyclic unit sign chart on an odd prime power are nonzero. At the order-p^k packet, isolate any nonzero child of the centered coset modulo p^(k−1). The parent mean is zero by oddness, and the child mean is nonzero because it averages an odd number of unit signs. Thus the three packet reversals at p³ are all distinct, as are their combinations.

If an individual reversal of an orthogonal packet P is legal, then at each coordinate Pa is either zero or a itself (the old and new sign are equal or differ by −2a). Hence for two legal single packets P,Q the pointwise product (Pa)(Qa) is either zero or one away from the origin, and is zero at the origin. Their inner product is zero by orthogonality, so these pointwise supports are disjoint. Flipping the two simultaneously is therefore legal, as is the remaining single flip obtained by global converse. The same argument implies arbitrary combinations of individually legal flips work at higher exponents as well; it does not classify those higher fibers.

The single-flip counts at levels 1,2,3 are A,B,A by the linked formula. A chart with both levels 1 and 2 legal has constant signs on all nonzero cosets modulo p, then constant signs on the nonzero children of the zero coarse coset modulo p², and an unrestricted odd word on the final central copy of Z/p. These are exactly three independent p-ray sign patterns, giving J. Conversely all such nested charts have all three single flips legal. Every pairwise intersection is the same J charts by the orthogonality argument. Thus the counts of charts permitting three, one, or zero single flips are respectively J, 2A+B−3J, and N−2A−B+2J. Each single flip supplies two distinct representatives after including the converse, so dividing by the indicated fiber sizes gives the result.

The distinction from p² is visible at the middle layer: many aliases exist even when their outer cosets admit different microscopic sign words with identical sums. This classifies exact labelled marked metrics, not arbitrary tournament isomorphism or any geometric tiling.

## Exact size-27 replay
```js
const n=27,m=13,G=new Map();
for(let q=0;q<1<<m;q++){
 const a=Array(n).fill(0);
 for(let i=1;i<=m;i++){a[i]=q>>(i-1)&1?1:-1;a[n-i]=-a[i];}
 const K=Array.from({length:m},(_,j)=>a.reduce((s,x,i)=>s+x*a[(i+j+1)%n],0)).join();
 G.set(K,(G.get(K)??0)+1);
}
const H={};for(const x of G.values())H[x]=(H[x]??0)+1;
if(JSON.stringify(H)!=='{"2":3960,"4":66,"8":1}')throw Error('metric count');
```
