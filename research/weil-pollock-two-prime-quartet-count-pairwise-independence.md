# Four Pollock transfer tests are pairwise independent, but their count is not binomial

At Q=27a² in the split-center chart, sample even centers a=2pq≤X with distinct split primes p,q. Let K count the unordered quartets of four distinct nonzero tetrahedral terms at that center and shell. With r=(3/π)arcsin(1/√27), the exact limiting probabilities for K=0,1,2,3,4 are
```
[(1−4r)², 8r−26r², 6r², 2r², 2r²]
 ≈ [0.067746, 0.590263, 0.205195, 0.068398, 0.068398].
```
The transition from center heights to independent uniform angle coordinates is the sector-theorem argument in [the failure-density note](https://github.com/eliottcassidy2000/math/blob/c0858ebb0bfead4396df47dfca2d947e16627806/research/weil-pollock-boundary-subthreshold-split-prime-densities.md). The exact transfer-class-to-quartet correspondence, including absence of zero indices at a=2pq and no duplicates from sign and units, is proved in [the finite packet-count note](https://github.com/eliottcassidy2000/math/blob/04bdadc0b643057d65c3f1ab6ed3f5e9c94d8beb/research/heraclitus-pollock-two-single-split-primes-exact-packet-counts.md). No claim about the frequency of representable general Pollock targets is made.

## Triangle computation

Normalize the unit period to one, and use 0≤x≤y≤1/2 for the sorted folded angles. The four tests are x<r, y<r, y−x<r, and x+y<r or x+y>1−r (boundary equalities do not affect the density). The sorted triangle has area 1/8, and 1/6<r<1/5.

- If y<r, the first three tests pass. The extra sum condition x+y<r has area r²/4 within this triangle, as does its complement there. These give counts four and three.
- If x<r≤y, the sum condition cannot pass, and the difference condition passes on area r²/2, giving count two. The other area r/2−3r²/2 gives count one.
- If r≤x≤y, the region y−x≥r gives zero and has area (1/2−2r)²/2. Among the rest, x+y>1−r contributes area r²/4 and count two. The residual area r/2−7r²/4 gives count one.

Divide the areas by 1/8 to obtain the vector. Equality of the three- and four-packet limiting probabilities follows from the two equal triangles under y<r.

## Why even the exact variance doesn't give independence

Before folding and sorting, the four tests are whether u, v, u+v, u−v modulo one are within distance r of zero. Every two different rows give a full-rank integer map from the two-torus to itself (determinant ±1 or ±2). Such a map is onto and pushes Haar probability to Haar probability. The four tests are thus exactly pairwise independent in the limiting angle model, with common success probability 2r. Their count has the same first two factorial moments as Bin(4,2r). The third factorial score is 10r² rather than 32r³, and all four succeed with probability 2r² rather than 16r⁴.

In particular no independent Bernoulli count has this limiting distribution. Since the support reaches 4 and stops there, such an independent count would have exactly four nonzero parameters. Its mean and variance force all four parameters equal by equality in Cauchy–Schwarz, leaving only the contradicted binomial model. The total-variation distance from Bin(4,2r) is 24r²(1−4r+2r²), approximately 0.26977 (subtract the probabilities, noting that precisely the 1- and 4-packet entries are larger than the corresponding binomial entries). This is not a failure of the angular prime asymptotic; it results from using four linear combinations of only two prime angles.

The [wheel third-order overlap](https://github.com/eliottcassidy2000/math/blob/593f925b1b45905a2c8e30a6a48e527cdf2a1f9b/research/gilbreath-wheel-third-order-tie-two-disjoint-prime-marks.md) is another exact test where lower scores do not determine the count law. The [cycle-lift wheel construction](https://github.com/eliottcassidy2000/math/blob/80dbd73b42afc0df11689fff3edd66ad2227c642/research/weil-prime-wheel-cycle-lifts-isolate-arbitrary-order.md) separates equality of named low-order data from equality of the full generating function. The [high-wheel mixture atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/83cc0bd0b5d8d00fc2d6aa00385b8423be4f1e68/abstract-concepts/prime-wheel-poisson-binomial-fails-without-low-phase-conditioning.md) gives a different obstruction, already at pair order; here pairwise independence really holds.

For comparison, the exact histogram below, for the 3160 pairs with both primes below 1000, is (214,1918,677,219,132). This finite check uses integer rotations and is not part of the limiting-sector proof.
```js

function primes(B){return Array.from({length:B-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});}
function splitter(p){
 for(let y=1;3*y*y<4*p;y++){const x=Math.sqrt(4*p-3*y*y);if(Number.isInteger(x)&&x>0&&x%2===y%2)return [BigInt(x),BigInt(y)];}
 throw Error(p);
}
function probe(pe){
 const a=2n*pe.reduce((z,[p,v])=>z*BigInt(p)**BigInt(v),1n);
 let reps=[[0n,3n*a]];
 for(const [p,e] of pe){
  const pp=4n*BigInt(p),[x,y]=splitter(p),c=x*x-3n*y*y,d=2n*x*y, out=[];
  for(const [u,v] of reps)for(let j=-e;j<=e;j++){
   let [s,t]=[u,v];const z=j<0?-d:d;
   for(let k=0;k<Math.abs(j);k++){
    const n=c*s-3n*z*t,w=z*s+c*t;
    if(n%pp||w%pp)throw Error("nonintegral");
    [s,t]=[n/pp,w/pp];
   }out.push([s,t]);
  }reps=out;
 }
 const abs=x=>x<0n?-x:x, hits=new Set();
 for(let z of reps)for(let i=0;i<6;i++){
  const [x,y]=z;if(x*x+3n*y*y!==27n*a*a)throw Error("norm");
  if(abs(x)<a&&abs(y)<3n*a)hits.add([abs(x),abs(y)].join());
  if((x-y)%2n)throw Error("parity");z=[(x-3n*y)/2n,(x+y)/2n];
 }
 return {a:String(a),hits:[...hits]};
}

const S=primes(1000).filter(p=>p%3===1),out=Array(5).fill(0);
for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)out[probe([[S[i],1],[S[j],1]]).hits.length]++;
if(String(out)!=="214,1918,677,219,132")throw Error("count check");

```
