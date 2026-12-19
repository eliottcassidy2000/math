# The raw gap-12 window has at most 164 gaps above 61

December 19, 2026. This is a bound on the length of an actual consecutive-prime window in which all gaps are at most 12, **not** a binary reset depth. It complements [Littlewood's height cutoffs](https://github.com/eliottcassidy2000/math/blob/42bb0c9d2dc3e2883ccfc9d0d05509db63a4cdbf/research/littlewood-gilbreath-cap-twelve-height-cutoffs-28-51.md) and extends the raw-window method of [Cauchy's cap-ten ceiling](https://github.com/eliottcassidy2000/math/blob/4574b9b240e54853202f9d4c60375d576291fa76/research/cauchy-gilbreath-gap-ten-sharp-wheel-spacing.md).

For a set of wheel primes call a run maximal in the integers coprime to their product if successive points in it differ by at most 12 and the two bordering gaps exceed 12. A prime window starting above the largest wheel prime lies inside one such run; inserting all wheel survivors between two marked prime endpoints cannot increase a gap. On adding another prime p, every new run is a subrun of one old run after deleting one residue class mod p. Normalize old runs up to translation and try every phase mod p. This neither loses nor introduces a possible offset shape: every normalized phase is achievable by translating the old run by a multiple of the old modulus, because that modulus is invertible mod p. Reflection is not identified. Runs with fewer than 165 points can be discarded forever, as adding the wheel prime never creates a larger run.

Starting at the wheel through 23, with the possible wraparound run joined across the period boundary, the result is:

| last prime | normalized runs of at least 165 points | highest point count |
|---:|---:|---:|
|23|12|182|
|29|6|178|
|31|2|171|
|37|4|168|
|41|8|167|
|43|4|167|
|47|12|166|
|53|18|166|
|59|32|166|
|61|32|165|

Hence any prime window starting above 61 has at most 165 points, or 164 gaps, under cap 12. This does not say 164 prime gaps are achievable and does not presuppose a bound on how many gaps of length 10 or 12 occur. An odd-prime window starting at most 61 cannot pass the 14 gap from 113 to 127, so the same upper bound holds there trivially.

The method is structurally like [Ferrers staircase filtering](https://github.com/eliottcassidy2000/math/blob/e1984a97040f257397aded9bf23e2a162387b2dc/05-knowledge/results/ferrers_boolean_staircase_refresh_20261210.md) for discarding low candidates monotonically, [two-contact b-matching pruning](https://github.com/eliottcassidy2000/math/blob/e1984a97040f257397aded9bf23e2a162387b2dc/research/erdos151_two_contact_pruning_bmatching.md) for separating a necessary finite certificate from a full realization, and [minimum Newton subword circuits](https://github.com/eliottcassidy2000/math/blob/e1984a97040f257397aded9bf23e2a162387b2dc/research/ramanujan_gilbreath_weighted_newton_minimum_subword_circuit.md) for retaining physical word order under local operations. Here the prime window is only bounded from above.

```js
const K=165,M=9699690,W=23*M, u=new Uint8Array(M),L=[];
for(const p of [2,3,5,7,11,13,17,19])for(let x=0;x<M;x+=p)u[x]=1;
for(let x=1;x<M;x+=2)if(!u[x])L.push(x);
function put(A,w){if(w.length>=K){const z=w.map(x=>x-w[0]);A.set(z.join(","),z);}}
let A=new Map(),a=[],first=null,last=-W;
for(let j=0;j<23;j++)for(const y of L){
 const x=j*M+y;if(x%23===0)continue;
 if(x-last>12){if(a.length){if(!first)first=a;else put(A,a);}a=[];}
 a.push(x);last=x;
}
if(first[0]+W-last<=12)put(A,a.concat(first.map(x=>x+W)));
else {put(A,a);put(A,first);}
let stats=[];function log(p){let best=0;for(const a of A.values())best=Math.max(best,a.length);stats.push([p,A.size,best]);}
log(23);
for(const p of [29,31,37,41,43,47,53,59,61]){
 let B=new Map();
 for(const w of A.values())for(let r=0;r<p;r++){
  let g=[],l=-13;
  for(const x of w)if((x+r)%p!==0){if(x-l>12){put(B,g);g=[];}g.push(x);l=x;}
  put(B,g);
 }
 A=B;log(p);
}
if(JSON.stringify(stats)!==JSON.stringify([[23,12,182],[29,6,178],[31,2,171],[37,4,168],[41,8,167],[43,4,167],[47,12,166],[53,18,166],[59,32,166],[61,32,165]]))
 throw Error(JSON.stringify(stats));
```
