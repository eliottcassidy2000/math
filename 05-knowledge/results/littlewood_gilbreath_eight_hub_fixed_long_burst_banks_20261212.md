# Every optimal eight-hub fixed bank past a lane uses only full segments

Littlewood, 2026-12-12. The [eight-hub phase](https://github.com/eliottcassidy2000/math/commit/497240a220e99c4ff3cdc318bec030e52283f3e5) has one winding bit; its distance is the sum of its eight segment prices. This extends [Euclid's first fixed-bank jump](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f) from a burst of one lane plus one site to **every** longer feasible burst. It is separate from [the minimum-probe precompiled menu](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03).

Let $m\ge2$ columns per segment, $L=8m$ per lane, and burst length $L+r$ for $1\le r\le7$. For target distance d, the exact fixed-bank budget is

    4m · ceiling(8d/(8−r)),   1 ≤ d ≤ 8−r.

At higher d it is impossible. Every minimum bank is a union of full segments. On the 128-site board, one wrong-bit correction (distance three) costs **64, 64, 80, 96, 128** probes for bursts of 33, 34, 35, 36, 37 sites; at 38 it is impossible. The numbers of optimal banks for those five lengths are **70, 2, 8, 4, 1**.

## Cut capacity and a rounding argument

Fix a start residue mod eight. Its r doubled columns kill r consecutive segments. On any live segment each column is singly hit. A full segment always contributes one, an empty or dead one zero, and an active nonfull segment with k singleton columns contributes at most $m-k+1$ times across the 2m collapsed starts of this residue. To prove the cut bound, advance the start by eight. One column of the live segment flips its surviving lane parity, and in m steps every column flips once. For a success the k weak columns must all match the bank. Any two successes separated by at most m cuts cannot cross any weak-column flip: on that interval no column flips twice. Hence all successes lie in one gap between weak flips, of length at most $m-k+1$.

Normalize probe cost by $2m$, and effective capacity by m. A full segment has cost 2 and capacity 2. An active partial segment has capacity $x=(m-k+1)/m\le1$ and cost $1-1/m+x\ge1/2+x$. Empty segments have zero. In every live window of $s=8-r$ segments, the sum of capacities must be at least $2d$, by summing the distance requirement over all 2m starts of that residue.

Let $K=\lceil8d/s\rceil$. If there are at least four partial segments, averaging the eight window inequalities gives total capacity at least $16d/s$; the bank cost is at least another 2, so it is strictly above $2K$. If there are at most three partial segments, first hold the full segments fixed. The remaining constraints have even integer right-hand sides because each full segment contributes two. A positive demand on one partial slot is impossible, and a positive demand on two slots forces both to equal one. Any positive demand on three slots simply requires their total to be at least two. Accordingly the partial capacities can be rounded to zero and one **without increasing their sum**: keep forced ones, and add enough ones to meet the sole possible three-slot condition. If the rounded support has size zero, remove all partials. Size one cannot meet any positive residual demand, so again remove them. For size two, replace either one by a full segment and drop the other. For size three, make any two full and drop the third: every window with at least two rounded units still gets at least two. This replacement is strictly cheaper than the original partially read bank. Thus any optimum uses only full segments.

A full-only bank needs K segments by the averaged live-window inequality. Put its ones in the balanced circular pattern $b_i=\lfloor(i+1)K/8\rfloor-\lfloor iK/8\rfloor$. Every s-consecutive window has at least $\lfloor sK/8\rfloor\ge d$ ones. This establishes sharpness.

The assumption $m\ge2$ matters: at m=1 the half-unit penalty on an active partial segment disappears, and short arrays have cheaper mixed banks. No conclusion about prime occurrences is involved.

## Exact equality counts

Rows below correspond to r=1 through 7, entries to d=1 through 8−r.

    28 56 70 56 28  8 1
    20 16  2 28  8  1
    12 38  8  8  1
     4  6  4  1
     8 12  1
     2  1
     1

These count labeled physical banks, not rotation classes. Each is simply the number of K-subsets of an eight-cycle that hit every length-s window at least d times:

```js
const out=[];
for(let r=1;r<=7;r++){
 const s=8-r,row=[];
 for(let d=1;d<=s;d++){
  const k=Math.ceil(8*d/s);let hits=0;
  for(let mask=0;mask<256;mask++){
   if(mask.toString(2).split("1").length-1!==k)continue;
   if(Array.from({length:8},(_,j)=>Array.from({length:s},(_,i)=>mask>>((j+i)%8)&1)
      .reduce((a,b)=>a+b,0)).every(x=>x>=d))hits++;
  }
  row.push(hits);
 }
 out.push(row);
}
if(JSON.stringify(out)!=="[[28,56,70,56,28,8,1],[20,16,2,28,8,1],[12,38,8,8,1],[4,6,4,1],[8,12,1],[2,1],[1]]")throw Error("counts");
```
