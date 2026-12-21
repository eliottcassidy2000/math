# The Selfridge arithmetic reader has seven essential phase types

Extend [Parmenides' marked exponent trie and phase-read census](https://github.com/eliottcassidy2000/each-problem/blob/4e243e86bf09df7601a22269896a654db2b32060/sierpinski-78557/marked-exponent-trie-and-fractal-cover-readout.md) and distinguish [his overlap-count pool](https://github.com/eliottcassidy2000/each-problem/blob/92ab49e6ae8d6326e7a4c149dc19d2fde7e24337/sierpinski-78557/pair-overlap-pool-and-contiguous-readout.md) from a simple OR of arithmetic hole indicators. We use the 30 multiplier classes in the late two-color Rule 90 trace of 78,557. A query here is about an actual uncovered phase with the seven original primes, not an original XOR color bit.

## A small dual certificate for the seven phase reads

Group the 36 phases by which of the 29 false aliases are dark there. This gives eight groups, in order:
```
0, 8, 20, 24, 32
1, 13, 21, 25, 33
2, 6, 14, 18, 26
3, 7, 15, 19, 31
4, 12, 16, 28
5, 9, 17, 29
10, 22, 30, 34
11, 23, 27, 35
```
For each of the first seven groups there is an alias dark at **exactly that whole group**, namely, in that order,
`121499311, 79071263, 37438789, 107091437, 88411321, 28098731, 4350799`.
Every false alias is dark in at least one of the first seven groups. Therefore an arbitrary collection of individual phases certifies coverage **iff** it meets each of those seven disjoint groups. The eighth group is optional. This replaces the large seven-subset search by explicit dual witnesses and immediately gives the 40,000 optimal sets: choose one phase from each group, sizes 5,5,5,5,4,4,4.

## Proper CRT rectangles

Define a query to report whether there is any hole in a rectangle A mod 4 × B mod 9, where both A and B are nonempty proper subsets. Charge one pooled query and additionally track the actual phases touched. Under area caps 1, 2, 3 and 4 the least numbers of pooled queries are **7, 4, 3, 2**. Lower bounds follow from the seven requisite classes; one rectangle in this model cannot do the job even with an arbitrary area cap, since every mod-4 row has a requisite group. Witnesses at caps two and three are
```
cap 2: {10,28}, {9,18}, {1,19}, {0}
cap 3: {10,19,28}, {0,9,18}, {1}
```
At cap four use {1,9,10,18} and {0,19,27,28}. Two cap-four rectangles need eight distinct phases, not seven; another pair, {0,1,9,10,18,28} and {19}, achieves seven if a six-cell panel is allowed. Thus two pooled reads really can retain the whole decision, but grouping four checks at a time can cost one extra phase. This does not treat a rectangle OR as a constant-time number-theoretic operation.

## Literal phase reads under a wrong answer and an erasure

With one lie and one flagged erasure, a fixed literal-phase bank needs four reads per requisite group by its single-group false alias, so the exact budget is **28**. Each group has at least four physical sites, so this is attainable without rereading any phase. Feedback needs exactly **16**. To see this, erase the first read. With one possible lie and 14 remaining reads, the all-zero transcript must query every group at least twice. It uses exactly two of each and ends on some group G. Change the final reply to one: the cover with a final lie and the single-group G alias lying at its first G read are then indistinguishable. This proves the lower bound. For the upper bound, use two fresh nonerased phases per group; if they disagree, the lie has been spent, so a third resolves that group. Two ones already witness noncoverage. One erasure costs one additional physical phase and the groups have enough copies (at most four attempts in any group). These numbers differ from the [original two-color sidecar](https://github.com/eliottcassidy2000/math/blob/a25606b23c1d24fce4aa170d1abd8b8f6606440e/research/heraclitus-selfridge-rule90-noisy-sidecar-sharp-mixed-budget.md), which queries an XOR color bit, not literal darkness.

## Exact replay

The data are recalculated from the inherited arithmetic fiber. Group signatures are named by their first occurrence in phases 0,…,35. The final check scans only 1,326 cap-four rectangles (not arbitrary phase subsets).
```js
const P=[3,5,7,13,19,37,73],T=[[5,11,8,6,72],[3,11,11,6,9]];
const rows=[];for(let a=0;a<3;a++)for(let b=0;b<5;b++)for(const tail of T)rows.push([a,b,...tail]);
function dark(row,i){return !P.some((p,j)=>(row[j]*2**i+1)%p===0);}
const H=Array.from({length:36},(_,i)=>rows.reduce((m,r,j)=>m|(dark(r,i)?1<<j:0),0));
const G=[...new Set(H)],p=H.map(z=>G.indexOf(z));
const S=rows.map(r=>p.reduce((s,j,i)=>s|(dark(r,i)?1<<j:0),0));
if(G.length!==8||S.filter(x=>!x).length!==1||S.some(x=>x&&(x&127)===0)||
   Array.from({length:7},(_,i)=>1<<i).some(x=>!S.includes(x)))throw Error("essential sets");
const R=[];
for(let a=1;a<15;a++)for(let b=1;b<511;b++){
 const X=[];let s=0;
 for(let i=0;i<36;i++)if((a>>(i%4)&1)&&(b>>(i%9)&1)){X.push(i);s|=1<<p[i];}
 if(X.length<=4)R.push([s,X]);
}
let min=36,count=0;for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)
 if(((R[i][0]|R[j][0])&127)===127){count++;min=Math.min(min,new Set([...R[i][1],...R[j][1]]).size);}
if(R.length!==1326||count!==1040||min!==8)throw Error("rectangle budget");
```
