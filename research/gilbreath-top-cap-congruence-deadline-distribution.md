# Density of the top-cap staircase deadline

The [one-low-mark rectangle](https://github.com/eliottcassidy2000/math/commit/08272366d130c055eab1612eca80fbf4521bbf2e) determines the exact last top-cap depth D(M) allowed by all prime congruences for normalized cap M. Here we average over **integer cap values**, not over the distribution of gaps in the primes. This is a congruence-model deadline for the original maximum only.

**Results.** The top cap is excluded by cut four for exactly **14/15** of cap values in natural density. The mean last surviving depth lies between **1.5476439 and 1.5476502** (rounded outwards); the mean guaranteed exclusion cut is one larger. Caps requiring the logarithmic-scale upper bound are sparse, but they do exist in the congruence model.

## Empty rectangle, one prime, and the first census

For M=0 mod 3 the deadline D is 0, and for M=1 mod 3 it is 1 (the two-leaf extremal pattern is itself admissible). Otherwise put A=M+1 and let p be the first odd prime not dividing A. The rectangle contains (0,p−3): all smaller odd primes see at most two classes, and primes p or larger see fewer labels than residues. Thus **p−3≤D**; the extreme-ancestor/Pascal criterion gives D≤2p−4. In particular every value with p≥7 has D≥4.

At q not dividing A write r=A^(-1) mod q. Eliminating the vacancy from the rectangle gives the following exact inequalities:
```
k,l ≤ q−2;
if r=1: k+l≤q−3;
if r>=2: k+l≤2q−2−r.
```
To check the last equivalence, when k≤q−r choose vacancy r−1, and the sum bound holds automatically. When k>q−r the largest available vacancy is q−1−k, whose forward distance from r wraps; this gives precisely the displayed bound. The maximal no-carry sum under one prime is then min(the sum bound, 2B−1), where B is the largest power of two ≤q−2. Indeed all totals through 2B−1 split into one coordinate 0 or B and the other in [0,B−1]. At p=5 this gives D=(2,3,3,3) for r=1,2,3,4; no larger prime can matter when there are at most five sites. Thus D≤3 exactly when 15 does not divide A, proving the density. At p=7 the six outcomes are (4,7,7,7,7,6).

## Exact finite averaging and the tail

Conditional on first omitted prime p, r at p is uniform on 1,…,p−1, and each relevant larger wheel independently gives r uniform on 0,…,q−1, with 0 meaning q divides A and imposes no constraint. This is just CRT. Compute the finite census on all no-carry pairs, retaining only the largest mutually allowed sum:

| p | Independent wheel states | Sum of D |
|---:|---:|---:|
| 5 | 4 | 11 |
| 7 | 6 | 38 |
| 11 | 2,210 | 27,266 |
| 13 | 204 | 2,865 |
| 17 | 16 | 239 |
| 19 | 372,186 | 8,954,227 |

The contribution through p=19, plus the two easy modulo-three cases, is exactly 155197696487/100280245065. Remaining caps are multiples of A by the odd primorial B₀=4,849,845 (i.e. B₀ divides A), of density 1/B₀. They contribute at least 20/B₀ because p≥23. Label the remaining primes p_j beginning at p_0=23. Bertrand's bound gives p_j≤23·2^j, and the density that the first omitted prime is p_j is no greater than 1/(B₀·23^j). The tail contribution is therefore at most (46/B₀)/(1−2/23). These majorants also justify passing to the mean over caps: for 1≤M≤X the count of A divisible by a primorial is at most (X+1) divided by that primorial, giving the same summable bound up to 1+1/X.

## Replay

```js
const primes=[3,5,7,11,13,17,19,23,29,31,37,41];
function census(p){
 let K=[];
 for(let i=0;i<=p-2;i++)for(let j=0;j<=p-2;j++)if(!(i&j))K.push([i,j]);
 K.sort((a,b)=>a[0]+a[1]-b[0]-b[1]);
 const D=K.at(-1).reduce((a,b)=>a+b), Q=primes.filter(q=>q>=p&&q<=D+2);
 const mask=Q.map(q=>Array.from({length:q},(_,r)=>K.reduce((m,[k,l],i)=>
    m|((!r||(k<=q-2&&l<=q-2&&(r===1?k+l<=q-3:k+l<=2*q-2-r)))?1n<<BigInt(i):0n),0n)));
 let N=0,sum=0;
 function go(j,b){
  if(j===Q.length){const [i,h]=K[b.toString(2).length-1];N++;sum+=i+h;return;}
  for(let r=+(j===0);r<Q[j];r++)go(j+1,b&mask[j][r]);
 }
 go(0,(1n<<BigInt(K.length))-1n);
 return [p,N,sum];
}
const rows=[5,7,11,13,17,19].map(census);
if(rows.map(r=>r.join()).join(";")!=="5,4,11;7,6,38;11,2210,27266;13,204,2865;17,16,239;19,372186,8954227")
 throw Error(JSON.stringify(rows));
```

The first two modulo-three cases include the familiar alternating extreme row and the one-low-mark geometry. The density does **not** imply four cuts for 14/15 of prime cones: actual caps are not chosen uniformly from the integers, the method controls only the maximum, and prime-start exceptions must be handled as in the original theorem.