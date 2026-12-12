# Silent tournament rewrites: the leading carriers at every sublinear edit size

Extend [Weil's two-flip law](https://github.com/eliottcassidy2000/math/commit/b3e71e74f5c1c44247e6e594fe0c045226ee6096). In a uniform labeled n-vertex tournament, a silent k-mask reverses exactly k arcs without changing the isomorphism class. For k≥1 and k=o(n), let P_k be the probability that at least one exists. Then uniformly in this range,
```
P_(2r+1) = C(n,2) C(n−2,r) 2^(−(n−2)) + 2^(−2n+o(n)),
P_(2r)   = C(n,3) C(n−2,r) 3^r 4^(−(n−2))
           + 3 C(n,4) C(2n−6,r−1) 4^(−(n−3)) + 2^(−3n+o(n)).
```
The last terms stand for signed errors of the indicated orders. With conditional probability 1−o(1), an odd mask is unique and comes from one transposition. An even mask comes from exactly one of two carriers: a 3-cycle gives two distinct masks, while two transpositions give one. For fixed r, the even conditional 3-cycle fraction is
```
3^r / [3^r + 3r·2^(r−1)].
```
At r=1 this is the two-flip 50/50 split. The double-transposition side leads for r=2,3,4, and the cyclic side takes over at r=5 (ten edits) and for all subsequent fixed r; if r→∞ with r=o(n), the cyclic fraction tends to one.

## Exact local transfer laws

As in the signed orbit law, a chosen flip mask is consistent on a permutation orbit if its parity equals the orbit's sign twist. The choices on distinct pair-orbits are independent before conditioning, and uniform over the corrected parity class within each orbit.

- A single transposition forces one changed internal arc, and the n−2 outside two-orbits each contribute 0 or 2 with equal probability. Therefore it produces only odd k and exactly one mask.
- A given 3-cycle has n−2 length-three, positive-twist pair-orbits. Each has zero changes with probability 1/4 and two with probability 3/4. The two inverse cycles give distinct masks if r≥1: their two-element masks differ in each of the exceptional length-three orbits. We count the carrier once per support triple, not twice.
- A product of two disjoint transpositions forces two changed arcs. There are 2n−6 remaining length-two, positive-twist pair-orbits, each again fair between 0 and 2. This permutation is its own inverse, so the mask is unique. There are three pairings per support four-set.

These are the only supports of size ≤4 for the leading respective parities: a 4-cycle has one odd-twist orbit, so cannot contribute to an even mask. The exact mixtures follow without guessing independence between relabeling certificates.

## Why large supports and double counting are negligible

Write s for the support size and c for the number of nontrivial vertex cycles. The orbit deficit is at least (s−c)(n−s) from cross incidences alone. For s≥8 one can use the stronger signed-orbit bound s(2n−s−2)/4: inside the support at most s/2 pairs can be fixed, and each other pair-orbit saves at most half the corresponding number of unconstrained bits. A mask for a fixed permutation is confined to at most sn arcs, and there are at most n^s permutations. Hence the counting factor from permutations and masks is bounded by n^s (e sn/k)^k. When k=o(n), its log₂ is o(sn), uniformly in s: use k log₂(n/k)=o(n) and log₂(s)≤s. For bounded s the factor is 2^o(n), including cases s≤7. Thus all omitted odd carriers cost 2^(−2n+o(n)), and all omitted even carriers cost 2^(−4n+o(n)); for example take s≤16 separately and apply the quadratic bound at larger s. Sums over support sizes cost only a polynomial prefactor.

For overlaps between distinct leading carriers, condition on the exceptional outside vertices (at most k per carrier). This costs only 2^o(n) choices of subsets for k=o(n). Beyond those vertices and the O(1) support, every outside vertex must see each vertex block uniformly. Two distinct odd carrier partitions have join rank at least two. Two distinct even carrier partitions have join rank at least three (every leading even partition individually has rank two). The independent per-vertex equality costs give overlap errors 2^(−2n+o(n)) and 2^(−3n+o(n)), respectively. This also leaves a single carrier with high conditional probability. For r→∞, the ratio of the cyclic term to the double-transposition term has natural logarithm r log(3/2)−log r+O(1+r²/n), hence the cyclic side dominates. This describes a rare labeled tournament event, not a statement about adversarial edit sets or an absolute shtuka.

## Replay

Compare the three complete local transfer laws against literal relabeling over 6,393,040 labeled tournament/carrier pairs through n=7. The replay checks all attainable mask weights, not just two.

```js
function replay(){
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const choose=(n,k)=>!Number.isInteger(k)||k<0||k>n?0:Array.from({length:k},(_,i)=>i+1).reduce((z,i)=>z*(n+1-i)/i,1);
let comparisons=0,out=[];
for(let n=3;n<=7;n++){
 const E=[],L=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){L[i][j]=L[j][i]=E.length;E.push([i,j]);}
 for(const t of ["2","3","22"]){
  if(t==="22"&&n<4)continue;
  const p=Array.from({length:n},(_,i)=>i);
  if(t==="3"){p[0]=1;p[1]=2;p[2]=0;}else{p[0]=1;p[1]=0;if(t==="22"){p[2]=3;p[3]=2;}}
  const dst=E.map(([i,j])=>1<<L[p[i]][p[j]]),off=E.reduce((a,[i,j],k)=>a^((p[i]>p[j])*dst[k]),0);
  const z=1<<E.length, move=new Uint32Array(z),hist=Array(E.length+1).fill(0);
  for(let x=0;x<z;x++){
   if(x){const b=x&-x;move[x]=move[x^b]^dst[31-Math.clz32(b)];}
   hist[pc(x^move[x]^off)]++;comparisons++;
  }
  for(let k=0;k<hist.length;k++){
   const y=t==="2"?choose(n-2,(k-1)/2)*z/2**(n-2):
    t==="3"?choose(n-2,k/2)*3**(k/2)*z/4**(n-2):
    choose(2*n-6,(k-2)/2)*z/4**(n-3);
   const ok=Number.isInteger(t==="2"?(k-1)/2:k/2)?y:0;
   if(hist[k]!==ok)throw Error([n,t,k,hist[k],ok]);
  }
  out.push([n,t,hist.filter(x=>x)]);
 }
}
return {comparisons,out};}
console.log(replay());
```
