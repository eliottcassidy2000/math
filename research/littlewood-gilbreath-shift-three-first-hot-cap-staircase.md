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

## Addendum: depth six realized on consecutive primes

The unique cap-eight word occurs at **39,359,808,871**, with required offsets `0,12,22,36,42,48,52,60,76,82,88`. The two positive-depth histories are `1,1,1,1,0,2` and `0,1,0,1,1,2`: both the depth and the first hot height agree. Trial division through the square root verifies all eleven marked primes. Every odd offset is composite since the start is odd; divisors for the even, unmarked offsets are listed here:
```
3: 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86
5: 4,24,34,54,64,84
7: 16,30,58,72
11: 46
29: 10
41: 28
401: 66
479: 18
2459: 40
11489: 70
76159: 78
152441: 6
```
The only starts where the 2–11 wheel could exclude a real odd-prime block are 3, 5, 7, 11. Direct replay of the first eleven odd primes from each of these starts finds no common first hit at depth 6. Thus **8 is also the exact actual-prime minimum half-gap cap at depth six**. This does not assert a minimum span among larger caps.

## Addendum: sharp packing at every integer threshold

Combine the one- and two-column exclusions with the [general threshold chain](./gilbreath-shift-three-threshold-chain-sharp.md). At any threshold B≥1, for any fixed first hot depth r≥4, successive marked columns have gaps at least three. A run of B+1 consecutive gaps of three is impossible: the cold heights, three rows up, strictly descend along those marks and there are only B+1 values in 0,…,B. Therefore the upper density of simultaneous first hits is at most (B+1)/(3B+4). In a finite interval of N columns, k marks need width at least `1+3(k−1)+floor((k−1)/(B+1))`.

It is sharp on positive integer tapes, already at depth four. Construct the period of row **one** by stitching, for a=B,B−1,…,1, the stencils `(a,a+B,a+2B,a−1)` with shared endpoints. After the last anchor 0 put three entries `0,0,2B` and repeat. The period has length 3B+4. To lift to a positive row zero, start at 1 and add the entries across the first period, then subtract those same entries across the second period and repeat. The absolute differences are exactly the stitched row one. At an anchor a>0, the local rows have left values a,B,0,B+1. At the terminal anchor 0, the values are 0,0,0,2B. Thus all B+1 anchors first hit at depth four with period 3B+4, attaining both the density and the finite interval bound. This is a bounded integer construction, not a claim that its periodic gap word can be realized by primes.
