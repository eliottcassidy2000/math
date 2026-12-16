# Fixed raw class reads in open intervals of the first Petersen placement

On the [first rooted fixed-gap layout](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md), limit reads to open, positive-width intervals between rational wrap slopes, with product below 31M. The two merger histories at each scale then give the same raw quotient parity. The exact fixed one-error class budgets for the six pentagon splits are **3,3,4,5,5,5**, on both rails and all sufficiently large roots in the two progressions. This is a full census for open intervals. It excludes thin neighborhoods of critical slopes, where offsets can create other raw rows. It is not a lower bound on all physical cells.

Represent a pentagon by the ten-bit mask of its sites and choose the member of each complementary pair containing 0. For a root slope a_i/b_i, quotient parity flips when the rational product ratio crosses j a_i/b_i. Group all simultaneous crossings before reading the next open interval. In units of 1/242, every crossing in the crop has integer coordinates. The parity only depends on these slopes, so the sweep is identical on both rails. Pick a rational interior ratio and use nearby diagonal cells; any fixed number of repeats of an open row is possible at distinct products. The two three-read splits are direct votes. With no direct vote, three reads cannot have cross-class distance three. Four reads work iff the sets of opposite-class pairs missed by the four rows are pairwise disjoint. In particular a nonperfect row cannot repeat in a four-read solution.

| Split mask | Exact fixed budget | One bank, open-interval quotient masks |
| ---: | ---: | --- |
| 55 | 5 | 311, 984, 567, 778, 27 |
| 539 | 5 | 485, 27, 515, 356, 573 |
| 203 | 3 | 203 three times |
| 391 | 3 | 632 three times |
| 109 | 4 | 111, 237, 898, 877 |
| 781 | 5 | 240, 777, 754, 251, 701 |

The four-read split 109 is the [marked shore with the separate full-crop lower bound](https://github.com/eliottcassidy2000/math/blob/47c75b4092e7e9a5b7f444820a4b467b691d2f77/research/collatz-thirty-wrap-marked-shore-four-raw-parity-reads.md). The additions here are the full six-way classification in the open model, the three five-cell upper banks, and the open-model exclusions of four for those three. For example the four rows attaining mask 109 lie in intervals (1716,1728), (2184,2268), (2592,2662), (4114,4158), in the integer slope units above. These are deterministic class reads, not diagnostics of which half of the merger pair was chosen.

```js
const Z=[[1,1],[21,11],[26,11],[27,22],[126,121],
 [156,121],[216,121],[336,121],[16,11],[36,11]];
const xs=Z.flatMap(([a,b],i)=>Array.from({length:30},(_,j)=>[(j+1)*a*242/b,i])).filter(([t])=>t<31*242).sort((x,y)=>x[0]-y[0]);
let m=0,W=new Map;for(let i=0;i<xs.length;){const t=xs[i][0];while(i<xs.length&&xs[i][0]===t)m^=1<<xs[i++][1];W.set(m,[t,xs[i]?.[0]??31*242]);}
function find4(C){
let vals=[...W].map(([m,band])=>{let h=0,k=0;for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(((C>>i)^(C>>j))&1){if(!(((m>>i)^(m>>j))&1))h|=1<<k;k++;}return [m,band,h];});
let pure=vals.find(v=>!v[2]);if(pure)return ["pure",pure];
function rec(at,b,S,X){if(!b)return X;for(let i=at;i<vals.length;i++)if(!(vals[i][2]&S)){const r=rec(i+1,b-1,S|vals[i][2],[...X,vals[i]]);if(r)return r;}return null;}return rec(0,4,0,[]);
}
const B=[[55,[311,984,567,778,27]],[539,[485,27,515,356,573]],
 [203,[203,203,203]],[391,[632,632,632]],[109,[111,237,898,877]],
 [781,[240,777,754,251,701]]];
for(const [C,rows] of B){
 if(rows.some(x=>!W.has(x)))throw Error("no open interval");
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
   if(((C>>i)^(C>>j))&1){
     const d=rows.filter(x=>((x>>i)^(x>>j))&1).length;
     if(d<3)throw Error("distance");
   }
 const F=find4(C), d=F?(F[0]==="pure"?3:4):5;
 if(d!==rows.length)throw Error("lower bound");
}
```
