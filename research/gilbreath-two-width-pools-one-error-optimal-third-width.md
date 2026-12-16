# A sharp third width makes Gilbreath overlap pools correct one wrong answer

This extends the [two-width staggered overlap recovery](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md). It is an exact query statement for supplied overlap entries, not a restriction on prime gaps.

On an oriented row with N overlap entries, query all width-k and width-(k+1) interval sums, where N≥2k+1. To correct one arbitrary wrong answer, **exactly k additional fixed interval queries are necessary and sufficient**. Take all intervals of width N−k+1: there are k of them. No knowledge of the heights is needed. The lower bound allows arbitrary choices of the additional intervals (even repeated queries) and holds for realizable nonnegative adjacent-minimum rows.

## Turn intervals into a cut code

Write p₀,…,p_N for prefix sums. A query [i,j) reads p_j−p_i; represent it as an edge ij. The number of answers on which two arrays differ is the number of measured edges on which their prefix difference is not constant. Any nonconstant difference changes at least one cut, and an indicator of a minimum cut attains the exact minimum. Thus the readout corrects one wrong answer if and only if this graph is 3-edge-connected. A concrete decoder drops each candidate erroneous edge in turn, integrates along a spanning tree, and tests all readings; the uniquely consistent prefix array with at most one discrepancy is the answer.

The lower bound applies even if overlap entries must be realizable minima of a nonnegative tape. Add a cut indicator to the prefix sums of an array of entries increasing in steps of three; resulting entry changes are in {−1,0,1}, so both arrays remain nonnegative and increasing if the first entry starts at least one. Any such increasing row is a minimum row of a nondecreasing tape (append a copy of the final element). Under the two given widths, exactly 2k vertices have degree two: the first k and last k prefix sites. Each must acquire an incidence before the minimum cut can be at least three. One extra query helps at most two, so at least k are needed.

## The third width closes every two-edge cut

Put n=N+1 and label the prefix sites 0,…,n−1. The width n−k queries are precisely the wraparound edges needed to complete the width k edges to the cyclic step-k graph on Z/n. The only other edges are the nonwrapping edges of length l=k+1. Suppose a nontrivial cut has at most two edges.

If no cyclic step-k edge crosses, the cut is a union of residue classes modulo g=gcd(n,k). The length-l edges advance the residue by one. At least two residue transitions cross. If 1<g<k, then g≤k/2, so each such transition appears at least twice among the n−k−1 consecutive permitted start sites. If g=k>1 then n≥3k, and all but at most one residue appear at least twice while the last appears at least once. Either way there are at least three crossings. For g=1 there is no nontrivial cut of this kind.

Otherwise at least two cyclic step-k edges cross, because the cyclic step graph is a union of cycles. Therefore no length-l edge crosses. The cut label is a binary periodic word modulo l, since each such residue forms a chain of length-l edges. If n≥3l−1, the nonwrapping step-k edges have at least 2l start sites and already count at least four crossings of that word. The remaining range is n=2l+t with 0≤t≤l−2. The nonwrapping step-k starts then see all residues modulo l, and see 0,…,t twice. Each nontrivial periodic cut has at least two adjacent transitions; hence each residue in 0,…,t must have the same word value as the preceding residue, and no wraparound step-k edge can cross.

The wraparound starts represent all residues except t, and their shift modulo l is −(t+1). Removing one directed relation from that cyclic shift does not disconnect any of its orbits. Hence the word is periodic modulo gcd(l,t+1), a period at most t+1. A full period of the adjacent relations just shown forces the word constant. This final contradiction proves 3-edge-connectivity. Since the extreme prefix sites have degree exactly three after the augmentation, the distance is exactly three.

The result protects full oriented overlap rows. If a wall certificate also needs a separate endpoint or a second depth, those readings must still be supplied; this is not a proof that the prime wall stays one.

## Exact finite boundary replay

```js
for(let k=1;k<=10;k++)for(let N=2*k+1;N<=6*k+12;N++){
  const E=[];
  for(const d of [k,k+1,N-k+1])for(let i=0;i+d<=N;i++)E.push([i,i+d]);
  const A=Array.from({length:N+1},()=>[]);
  E.forEach(([x,y],i)=>{A[x].push([y,i]);A[y].push([x,i]);});
  for(let skip=0;skip<E.length;skip++){
    const time=Array(N+1).fill(0);let t=0,bridge=false;
    function dfs(x,parent){
      time[x]=++t;let low=time[x];
      for(const [y,e] of A[x])if(e!==skip&&e!==parent){
        if(!time[y]){
          const h=dfs(y,e);low=Math.min(low,h);
          if(h>time[x])bridge=true;
        }else low=Math.min(low,time[y]);
      }
      return low;
    }
    dfs(0,-1);
    if(bridge||t!==N+1)throw Error([k,N,skip]);
  }
}
```
