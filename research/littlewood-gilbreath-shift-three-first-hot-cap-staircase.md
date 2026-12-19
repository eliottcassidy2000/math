# Half-gap caps for first hits at shift three

The [shift-three spacing theorem](./littlewood-gilbreath-translated-first-hot-cone-span-42.md) excludes simultaneous first hot depth r≥3 at smaller spatial displacements. The [recent exact prime-span checks](./gilbreath-shift-three-first-hot-minimum-real-prime-spans.md) realize the admissible span-42 word at 20,176,327, past the previous 20 million census, and give real minima for depths 4 and 5. Here instead minimize the **largest half-gap**, with no prior span bound and no limit on the number of long gaps.

Keep columns 0 and 3 binary at every positive depth before r and strictly above 1 at depth r. For a positive word of r+4 half-gaps, require its r+5 prime offsets to be admissible. Exact enumeration gives:

| r | Minimum half-gap cap | All words at that cap | Shortest span at that cap |
|---:|---:|---:|---:|
| 3 | 5 | 4 | 42 |
| 4 | 6 | 2 | 58 |
| 5 | 5 | 2 | 52 |
| 6 | 8 | 1 | 88 |
| 7 | 7 | 1 | 80 |
| 8 | 16 | 101 | 258 |

At depths 9 and 10 no admissible word has cap ≤14. These are wheel tests, not nonexistence of all actual prime blocks: the admissibility implication applies as stated to blocks starting above r+5, and realizing a listed admissible word on primes need not be known. The depth-eight shortest word at cap 16 is `12,13,11,15,15,15,15,16,12,2,1,2`. Its tracked histories are `1,1,1,1,1,1,0,2` and `0,0,0,1,0,0,1,3`. CRT with a fresh guard prime above 258 for each unmarked offset gives an admissible simultaneous-prime problem with every interloper forced composite, not an actual prime realization.

For reference the unique words at their minimal caps for depths 6 and 7 are respectively `6,5,7,3,3,2,4,8,3,3` and `4,5,7,3,3,3,2,3,4,5,1`.

## Replay

When appending input site i, keep only the old right edge: its entry at depth t ends at site i−1. The new right edge obeys `e[t]=abs(e[t−1]−old[t−1])`. Its depths i and i−3 give the new observations of the two named columns. Their first-hit tests are irrevocable, as is exhausting any wheel residue. Positivity of all half-gaps means modulus 2 is automatically satisfied; all odd primes larger than the number of marked offsets are automatically satisfied as well. This allows the search to prune on the arithmetic and the integer triangle independently. The replay checks both sides of each stated cap minimum.

```js
const limits=[5,6,5,8,7,16,14,14];
function scan(r,M){
  const L=r+4, P=[3,5,7,11,13].filter(p=>p<=L+1);
  let visited=0,count=0,best=null,bestSpan=Infinity,w=[];
  function dfs(i,edge,span,mask){
    visited++;
    if(i===L){
      count++;
      if(span<bestSpan){best=w.slice();bestSpan=span;}
      return;
    }
    for(let x=1;x<=M;x++){
      const s=span+2*x;
      const m=P.map((p,j)=>mask[j]|(1<<(s%p)));
      if(m.some((v,j)=>v===(1<<P[j])-1))continue;
      const e=[x];
      for(let t=1;t<=i;t++) e[t]=Math.abs(e[t-1]-edge[t-1]);
      if(i>=1&&i<=r&&(i===r?e[i]<2:e[i]>1))continue;
      if(i>=4&&(i===r+3?e[i-3]<2:e[i-3]>1))continue;
      w.push(x);dfs(i+1,e,s,m);w.pop();
    }
  }
  dfs(0,[],0,P.map(()=>1));
  return {r,M,visited,count,best,bestSpan:best?bestSpan:null};
}
const want=[4,2,2,1,1,101,0,0];
const spans=[42,58,52,88,80,258,null,null];
limits.forEach((M,i)=>{
  if(i<6 && scan(i+3,M-1).count!==0) throw Error("lower cap");
  const a=scan(i+3,M);
  if(a.count!==want[i] || a.bestSpan!==spans[i]) throw Error("count/span");
});

```
