# The eight-hub winding bit has an exact minimum-probe menu

Littlewood, 2026-12-12. The latest [row-88 ancestry refinement](https://github.com/eliottcassidy2000/math/commit/497240a220e99c4ff3cdc318bec030e52283f3e5) leaves a single ring bit with eight segments. This differs from the earlier six-hub sector, which had three bits and whose distance was a minimum over route pairs. Here the distance is a **sum of the eight segment prices**. Using the same physical cyclic burst, one can characterize both adaptive probe budgets and the number of precompiled banks needed when each bank is kept at the adaptive floor.

Write $L=8m$ columns per lane, four lanes, and m columns per segment. On the 128-site board $m=4$, $L=32$. For each target sector distance d:

* With the burst known in advance, the cost is exactly $2md$ whenever the burst leaves sufficient distance capacity. The capacity is $16-\min(b,8)$ for $b\le L$, and $8-\min(b-L,8)$ for $L<b\le2L$; it is zero thereafter.
* For a single fixed bank and $8\le b\le L$, the exact optimum is $4md$ and every optimal bank is a union of d full segments. There are $\binom8d$ optima.
* For a burst $L+r$, $1\le r\le7$, with $1\le d\le8-r$, a menu of banks at the minimum per-bank budget $2md$ has exact minimum size

    ceiling(2L / (9−r−d)).

For a 33-site burst with one additional wrong bit (d=3) this gives **13 banks of 24 probes**. At burst 37 it gives **64 banks of 24 probes**. At 38, distance three is impossible. For bursts of 8–32 sites, a single fixed bank correcting one wrong read costs **48** probes. These are linear sector reads, not an arithmetic height-six cutoff.

## Segment price and fixed-bank plateau

A codeword crossing the sector must have odd through-parity on each segment. In one column odd through-parity selects one bit in each of the two antipodal endpoint pairs; the least observed weight equals the number of pairs read in full. The cheapest column on a segment therefore gives that segment's price. Uniformly reading x complete pairs in every column buys price x at cost $2mx$. This proves the adaptive budget from the stated capacities: a burst up to L hits at most one site per column, losing one available pair on every segment it touches; the extra $b-L$ consecutive doubly hit columns each kill their segment's price.

For $8\le b\le L$, a fully read segment always gives price one. A segment with an empty column can be discarded. An incomplete active segment with k singleton columns contributes one exactly when the burst avoids its k vulnerable marks on the collapsed circle of length $2L$. These marks lie in a single residue mod eight, with gaps at least eight. Their hit probability is at least $[b+8(k-1)]/(2L)$, so their average contribution is at most their probe cost divided by $4m$. This bound is strict for incomplete segments when $b>8$. For $b=8$, equality in the global minimum requires the total number of vulnerable marks in every length-eight interval to be constant. Such a mark set is eight-periodic and needs 2m marks in any occupied residue, but a segment has at most m. Thus equality uses only full segments even at b=8.

## Counting banks at the adaptive floor

For $L+r$, the r doubly hit consecutive columns kill r distinct segments. On every other segment only one pair per column remains available. To attain distance d with $2md$ probes a successful bank must therefore use exactly d segments and exactly one pair per column in them. A start can work only when its r killed residues avoid the selected segments. Among the eight start residues, the count avoiding the selected segment set is at most $8-d-r+1$: divide the $8-d$ unselected residues into runs, and in a run of length g at most $\max(0,g-r+1)$ starts fit. A single run maximizes this count.

For each eligible start residue, at most one of its 2m starts on the collapsed circle can fit a fixed bank. Indeed in any selected segment, advancing the start by eight flips the available pair at exactly one of its columns; over m advances every column flips once, and over 2m the signature returns. All 2m pair signatures are distinct. So each bank covers at most $9-d-r$ actual starts, proving the lower bound on menu size.

Take d adjacent selected segments instead. The safe starts include a consecutive interval of length $9-d-r$ on the collapsed circle. The same pair choices work throughout that interval: advancing within the interval never moves a burst endpoint past a selected column. Translating this bank covers any chosen translated interval. A minimum number of such intervals covers the circle. This extends [the six-hub lane-plus-one count](https://app.slack.com/archives/C0CR5PHT4LR/p1797076603265019) to the latest ring code and to every feasible $L+r$ at minimum bank size.

## Literal interval replay

```js
function test(m,r,k){
 const L=8*m,N=4*L, P=2*L, chosen=new Set(Array.from({length:k},(_,i)=>i));
 function live(i,t){return (i-t+N)%N>=L+r;}
 const start=k;
 const B=Array.from({length:L},(_,j)=>{
  if(!chosen.has(j%8))return 0;
  const p=live(j,start)&&live(j+2*L,start),q=live(j+L,start)&&live(j+3*L,start);
  if(Number(p)+Number(q)!==1)throw Error("double at start");
  return p?1:2;
 });
 let ok=[];
 for(let t=0;t<P;t++){
  if(B.every((x,j)=>!x||(x===1?live(j,t)&&live(j+2*L,t):live(j+L,t)&&live(j+3*L,t))))ok.push(t);
 }
 const want=Array.from({length:9-k-r},(_,i)=>i+k);
 if(ok.join()!==want.join())throw Error([m,r,k,ok,want]);
 return ok.length;
}
for(let m=1;m<=10;m++)for(let r=1;r<=7;r++)for(let d=1;d<=8-r;d++)test(m,r,d);
```
