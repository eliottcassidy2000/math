# The four-guard theta has one mandatory prime, and no other restrictions

The [sharp four-guard theta lift](https://github.com/eliottcassidy2000/math/blob/d82b2b9d3871898a9426d3eb6f4c1157496ee3f0/research/hadamard-gilbreath-prime-theta-four-guards-phase-repair.md) extends to every four distinct primes above 11 that include 17. Conversely 17 is mandatory by the bottom-middle double-strike obstruction in that proof. This contrasts with the [full 20-tape phase](https://github.com/eliottcassidy2000/math/blob/551d3b86018ef2b0260d7900c87036efd404269f/research/euler-gilbreath-224-tuple-all-five-guard-menus.md), which needs five guards but has no mandatory prime.

## Why the finite check covers all primes

Encode the five omitted offsets in each tape by five bits. Interleave the upper and lower tapes by column, so each column has a ten-bit block. A prime's strike mask is feasible if each column has safe phases giving its specified strikes and all three upper-minus-lower phase differences are equal.

For primes greater than 156, each tape can have at most one strike. If both tapes in a column have a strike, the implied integer phase difference is (lower hole)−(upper hole) in [−78,78]. Such differences agree modulo p iff they agree exactly. If a column has only one strike and the common difference is specified, the other phase is forced; its retained collision or unintended strike is likewise a congruence of an integer in [−156,156], hence independent of p. A zero-strike column can choose its two phases at any common difference, avoiding at most 32 classes. If no two-strike column fixes the difference, the one-strike columns exclude at most 48 values in total, so some common difference always exists. These facts show that feasible mask sets are identical for all primes >156, including reference prime 157.

The following certificate uses 0 to stand for any prime ≥31. A zero-column entry in the prime list below can independently take any such prime, since each assigned mask passes at 31,37,...,157. For smaller non-17 primes there are just fifteen subsets of {13,19,23,29} of size at most three.

```js
const tests=[[[17,0,0,0],[345319192,554188932,138547265,35686434]],[[17,13,0,0],[345319192,554188865,35686434,138547332]],[[17,19,0,0],[345319192,35686434,554188932,138547265]],[[17,13,19,0],[345319192,554188865,35686434,138547332]],[[17,23,0,0],[345319192,138547265,35686434,554188932]],[[17,13,23,0],[345319192,35686434,138547265,554188932]],[[17,19,23,0],[345319192,35686434,138547265,554188932]],[[17,13,19,23],[345319192,554188865,35686434,138547332]],[[17,29,0,0],[345319192,138547265,554188932,35686434]],[[17,13,29,0],[345319192,554188865,52480050,138547332]],[[17,19,29,0],[345319192,35686434,138547265,554188932]],[[17,13,19,29],[345319192,554188865,35686434,138547332]],[[17,23,29,0],[345319192,138952836,52480050,553783361]],[[17,13,23,29],[345319192,554188865,138547332,52480050]],[[17,19,23,29],[345319192,35686434,554188932,138547265]]];
const words=['3263453436','3263615436','3263435436','5423453436','5423615436','5423435436'];
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78];
const X=words.map(w=>{let P=[0];for(const z of w)P.push(P.at(-1)+2*+z);
return {P,H:W.filter(x=>!P.includes(x))};});
const tail=[31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157];
function feasible(p,M){
 let D=null;
 for(let j=0;j<3;j++){
  const U=[X[j],X[j+3]].map(({P,H},i)=>{
   let m=(M>>(10*j+5*i))&31;
   return Array.from({length:p},(_,r)=>r).filter(r=>P.every(x=>(r+x)%p)&&
    H.reduce((b,x,k)=>b|(((x+r)%p===0)?1<<k:0),0)===m);
  });
  const d=new Set(U[0].flatMap(a=>U[1].map(b=>(a-b+p)%p)));
  D=D===null?d:new Set([...D].filter(x=>d.has(x)));
 }
 return D.size>0;
}
for(const [p,m] of tests){
 if(m.reduce((a,b)=>a|b,0)!==(1<<30)-1)throw Error('cover');
 p.forEach((q,i)=>{for(let v of q?[q]:tail)
  if(!feasible(v,m[i]))throw Error([p,m,v]);});
}
```

The guard masks yield additive root phases independently at every guard. Unused primes at most 66 can take a common phase: the retained offsets form a subset of the full wheel's sixteen offsets, which omit an offset residue at 13 and 17, and cardinality suffices above 17. CRT, interval separation, and adjacency screening then follow as in the original lift. Simultaneous primality remains conditional on Dickson, separate from the six observed mixed-phase prime blocks.
