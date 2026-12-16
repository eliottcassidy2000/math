# First hits at every seam force doubling, but not greedy optimality

Freeze the [width-eight alternating/full pair](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md), (50,10)^4 followed by 210^8. Write A(D) for (D,10)^4 and F(D) for D^8. On each adjoining seam require that the left-edge array at the preceding block's origin first exceeds its first gap at depth eight. This is a separate test at each origin. Retain joint prime-wheel admissibility of the entire tape.

Two models: independent even D on later blocks, or the original common filler/scale, i.e. D=10+40c with c a positive integer. The following maxima are sharp in their respective **frozen-pair** models.

| Blocks | Independent marked gaps | Common scale 40 |
| ---: | ---: | ---: |
| 3 | 560 | 770 |
| 4 | 1,260 | 2,090 |
| 5 | 3,830 | 5,450 |
| 6 | 7,970 | 12,650 |
| 7 | 16,100 | 30,650 |
| 8 | 33,650 | 61,530 |
| 9 | 67,670 | 125,570 |
| 10 | 136,490 | 251,930 |
| 11 | 275,870 | 538,010 |
| 12 | 552,080 | 1,078,130 |

With a common scale, greedily minimizing every extension works through six blocks and fails on the seventh: choosing 5,930 and 14,690 instead of the cheaper 5,450 and 12,650 lowers block seven from 31,490 to 30,650. With independent gaps the first greedy failure is block nine. Raising block eight from 33,650 to 33,800 lowers block nine from 68,450 to 67,670. Another branch wins at twelve blocks.

This continues the [three-block common-scale result](https://github.com/eliottcassidy2000/math/blob/df96cd36aec1be779a7acb937f48a93755b7e438/research/gilbreath-three-mixed-pascal-blocks-sharp-770.md), not a variable-C/K optimum. Compare the [original-hit-only train](https://github.com/eliottcassidy2000/math/blob/11a03a92b586fbe9c6fe7335483ac232dc65d889/research/littlewood-gilbreath-frozen-pair-independent-pascal-train.md), where six blocks cost only 560. All are admissible gap patterns, not assertions of consecutive-prime realization.

## Reduction and proof

All succeeding marked gaps must exceed 10 once the first hit is enforced. Indeed from F(D) the depth-eight value is |E−D| for next mark E>0. From A(D) it is ||E−10|−(D−10)|: the first difference row is constant D−10 except its last entry, and the second row has only one potentially nonzero entry. For D≥50 and E≤10 this is at most D, so that alternative cannot pass. For E>10, both masks give |E−D|. Shallower values after depth zero are zero, except possibly D−10 at depth one in A(D). Thus at each seam the exact condition is **E>2D**. If r further seams remain after proposing E, any feasible final gap exceeds 2^r E, which safely prunes the search.

Parity forces even gaps because a prefix begins at offset zero and any odd gap would fill both classes. Modulo 3, the prefix misses only residue 1 and ends at zero. F(E) must have E≡0 or its eight steps cover the wheel. A(E) must have E≡2: E≡0 would separately accumulate four steps of 10, and E≡1 would produce successive equal nonzero steps. Both allowed block types end back at zero. Modulo 5, A(E) has five pair endpoints spaced by E+10, and F(E) nine endpoints spaced by E. Thus 5 divides E in both cases. These force the candidate arithmetic progressions below. For all remaining primes test literal joint offsets; a prime larger than the address count cannot be filled. An already filled wheel cannot be repaired by further blocks.

## Replay

The bounds in the call are witness caps. The loop considers all branches through each bound, tightening it only on a valid result. A direct absolute-difference replay then checks every reported optimum against the original first-hit test.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199];
const base=[50,10,50,10,50,10,50,10,...Array(8).fill(210)];
const ext=(s,d)=>Array.from({length:8},(_,j)=>s==='A'&&j%2?10:d);
function offs(g){const a=[0];for(const d of g)a.push(a.at(-1)+d);return a;}
function pass(a){for(const p of P){if(p>a.length)break; if(new Set(a.map(x=>x%p)).size===p)return false;}return true;}
function search(N,cap,common){
 let upper=cap, solutions=[], nodes=0;
 function go(a,w,D){
  if(w.length===N-2){if(D<upper){upper=D;solutions=[];}solutions.push(w);return;}
  const room=N-3-w.length;
  const lo=2*D+1;
  for(const s of ['A','F']){
   const start=common?(s==='A'?50:90):(s==='A'?20:30),step=common?120:30;
   let d=Math.max(0,Math.ceil((lo-start)/step))*step+start;
   for(;d*2**room<=upper;d+=step){
    const v=a.slice();for(const g of ext(s,d))v.push(v.at(-1)+g);
    nodes++;
    if(pass(v))go(v,[...w,[s,d]],d);
   }
  }
 }
 go(offs(base),[],210);
 return {N,cap,common,upper,solutions,nodes};
}
const caps=[[560,1260,3830,7970,16100,33650,67670,136490,275870,552080],
            [770,2090,5450,12650,30650,61530,125570,251930,538010,1078130]];
function trace(g){const a=[];while(g.length){a.push(g[0]);g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}return a;}
for(let c=0;c<2;c++)for(let i=0;i<caps[c].length;i++){
 const cap=caps[c][i],r=search(i+3,cap,!!c);
 if(r.upper!==cap||!r.solutions.length)throw Error(JSON.stringify(r));
 for(const w of r.solutions){
  const g=base.concat(w.flatMap(([s,d])=>ext(s,d)));
  if(!pass(offs(g)))throw Error("wheel");
  for(let j=0;j<g.length-8;j+=8)
   if(trace(g.slice(j,j+9)).findIndex(x=>x>g[j])!==8)throw Error("first hit");
 }
}
```
