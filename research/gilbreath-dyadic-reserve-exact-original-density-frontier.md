# Exact Gilbreath binary-reserve frontier at fixed original density

The [matched original-density result](https://github.com/eliottcassidy2000/math/blob/be72d4bad3ada6ec22b00df7e98f935655b63266/research/weil-gilbreath-reserve-fixed-untransformed-tail-weight.md) gives the distribution at dyadic horizons. Here is the exact best and worst reserve obtainable from that density, at arbitrary width, with no gaps between the extremal values.

Use the cap-one binary-tail model, original length N, dyadic horizon k<N. The original word has exactly W ones. Its k residue lanes have lengths l_i. Set
```
J = max(0,W−k),       B = sum_i 2 floor((l_i−1)/2).
```
The possible reserves are **every integer** in the interval
```
[ max(ceil(J/2), J−B/2),   sum of the largest min(W,k) numbers floor(l_i/2) ].
```
For example at N=16, k=4, W=8 the interval is [2,8], so density alone can certify at most 2 in that model. At N=2k the range is [max(0,W−k),min(W,k)], as follows independently from the hypergeometric interpretation.

## Endpoint proof

The dyadic inverse XORs prefixes separately in each lane. Its first original bit toggles the entire transformed lane, which has no effect on the minority count. The other original ones are precisely the jumps between consecutive transformed bits. If a lane of length l has j jumps, its minimum possible minority count is ceil(j/2). Indeed its j+1 runs must alternate, and the side with fewer runs can receive exactly one site in each run; extra sites all go to the other side. Its maximum is 0 for j=0 and floor(l/2) otherwise: when j>=1, the required numbers of runs of either sign both fit into the two nearly equal populations. Every run length can then be assigned a positive integer.

The fewest jumps at original weight W is J, obtained by filling as many of the k free first lane entries as allowed. At J jumps, the least cost is at least ceil(J/2), and also at least J−B/2, because at most B jumps fit in the lanes charged an even number before a last odd increment. More explicitly, j_i<=2 floor((l_i−1)/2)+1_{j_i odd}, so at least J−B lanes must have odd j_i when J>B. Both bounds are attained: if J<=B fill two jumps at a time and, for odd J, add one more in a lane with capacity. If J>B first fill all even capacities, then use the J−B available odd increments. This lower envelope is nondecreasing in J, so allocating fewer ones to the free first entries cannot do better.

For the maximum, each lane with a positive score requires one original jump. If W<k, put a single jump in each of the W lanes with largest nonzero maximum (use any free first entries for leftovers) and choose balanced phase words. If W>=k, give one jump to every lane of length >=2 and distribute remaining ones arbitrarily; each already-activated lane can still attain its individual maximum with the resulting jump count. That proves the upper endpoint.

## No holes: a connected fixed-weight token graph

Join consecutive sites within each original lane. Also connect the first sites of all lanes by any tree. This site graph is connected. An adjacent exchange along a lane changes exactly one inverse bit when two different bits are exchanged, so its reserve changes by at most one. An exchange between first sites complements whole lanes and does not change their minority counts. The fixed-weight token graph on the connected site graph is connected: edge transpositions generate all site permutations. Follow any allowed path between an endpoint-minimizing and endpoint-maximizing word. With integer scores changing by at most one, it visits every intermediate reserve. This argument explains why the global spectrum can be gapless even though fixed transformed-target weights can impose parity holes.

The formula gives a sharp density-only certificate, not the leading Gilbreath wall and not a bound on incoming genuine prime gaps. Retaining lane counts, the analogous local range for a lane with W_i ones starts at ceil(max(0,W_i−1)/2) and ends at floor(l_i/2) if W_i>0, otherwise zero; lengths one contribute zero. Thus one can explicitly price the additional positional data that a certificate needs.

## Finite replay

The following tested 523,732 tape/horizon pairs and 543 fixed-weight fibers, including non-dyadic widths. 
```js
let tapes=0,cases=0;
for(let N=2;N<=16;N++)for(let k=1;k<N;k*=2){
 const l=Array.from({length:k},(_,r)=>1+Math.floor((N-1-r)/k));
 const B=l.reduce((s,v)=>s+2*Math.floor((v-1)/2),0);
 const gain=l.map(v=>Math.floor(v/2)).sort((a,b)=>b-a);
 const seen=Array.from({length:N+1},()=>new Set());
 for(let b=0;b<1<<N;b++){
  let W=0,d=0;for(let i=0;i<N;i++)W+=(b>>i)&1;
  for(let r=0;r<k;r++){let z=0,w=0;for(let i=r;i<N;i+=k){z^=(b>>i)&1;w+=z}d+=Math.min(w,l[r]-w)}
  seen[W].add(d);tapes++;
 }
 for(let W=0;W<=N;W++){
  const J=Math.max(0,W-k), lo=Math.max(Math.ceil(J/2),J-B/2);
  const hi=gain.slice(0,W).reduce((a,b)=>a+b,0);
  if(Math.min(...seen[W])!==lo||Math.max(...seen[W])!==hi||seen[W].size!==hi-lo+1)
     throw Error(JSON.stringify({N,k,W,lo,hi}));
  cases++;
 }
}
if(tapes!==523732||cases!==543) throw Error("coverage");
```
