# Exact trivalence cutoff on every odd prime-power Pollock ladder

For the [positive integral tetrahedral Vieta graph](https://github.com/eliottcassidy2000/math/blob/6622efdf46a864c3ed1dd7dd7337ffc007391e72/research/pollock-markov-tetrahedron-prime-centers-matching-composite-branching.md), fix the center m and allow all target fibers. A degree-three vertex exists at the odd prime-power center m=p^e exactly as follows:
```
p=3     e≥4
p=5     e≥3
p≥7     e≥2.
```
This is local trivalence, not a cubic component and not coverage of targets.

**Persistence.** The three moves are homogeneous in the frame and center together. Scaling m and (A,B,C) by the same positive integer scales all four original integral companion indices and all neighbors, preserving integrality, positivity, and distinctions modulo companion permutations. It suffices to check first-successful powers and exclude earlier ones.

**Uniform square family.** At m=p² and p≥7 use (A,B,C)=(2p,4p,−6p). The old and new frame sums of absolute values are at most 12p≤2p²−2: the changed entries are 24−2p, 12−4p, and 6p−8, respectively. Thus every packet is positive. The first new absolute magnitude is strictly below 2p, the second strictly between 2p and 4p, and the third strictly between 4p and 6p. Each move is integral with even quotient and gives a distinct absolute profile.

**The two small primes.** At m=81 use (18,36,54); at m=125 use (10,50,100). To exclude m=9,27,25 use the exhaustive loop below. At degree three all three fixed-pair products are nonzero and divisible by 2m; all three coordinates must be even by the even-sum condition on the original indices. The absolute bound 2m−2 follows from positivity. Companion permutation acts by all coordinate permutations and even sign flips, so ordered absolute magnitudes plus product sign determine its orbit. This justifies searching sorted positive magnitudes with either overall sign.
```js
function trivalent(m){
 const good=(a,b,c)=>Math.min(a+b+c,a-b-c,-a+b-c,-a-b+c)>=2-2*m;
 const key=(...x)=>x.map(Math.abs).sort((a,b)=>a-b).join()+":"+Math.sign(x[0]*x[1]*x[2]);
 function test(a,b,c){
  const u=-b*c/m-a,v=-a*c/m-b,w=-a*b/m-c;
  return [a*b,a*c,b*c].every(x=>x%(2*m)===0)&&good(a,b,c)&&good(u,b,c)&&good(a,v,c)&&good(a,b,w)&&
    new Set([key(a,b,c),key(u,b,c),key(a,v,c),key(a,b,w)]).size===4;
 }
 for(let a=2;a<2*m;a+=2)for(let b=a;b<2*m;b+=2)if(a*b%(2*m)===0)
  for(let c=b;c<2*m;c+=2)for(const z of [c,-c])if(test(a,b,z))return [a,b,z];
 return null;
}
for(const m of [9,25,27])if(trivalent(m))throw Error(m);
if(!trivalent(81)||!trivalent(125)||!trivalent(49))throw Error("witness");
```
The prime-center exclusion is in the linked source. These valuation ladders separate the first genuinely ternary local mutation register from the underlying three formal moves: two small primes need extra depth even though the formal geometry is unchanged.
