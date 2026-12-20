# One wrong report: a ternary checksum for the 47-wheel seed

Use the [47-wheel integer row-110 decision table](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md) on the first 262,144 half-gaps, with standard bands and parity. This complements [Cauchy's announced-erasure frontier](https://github.com/eliottcassidy2000/math/blob/edc20580f40a644a1e39b9d5ed2cfa5b1ca18c33/research/cauchy-gilbreath-row110-wheel47-one-erasure-frontier.md). Here a wrong report is silent and may corrupt one report arbitrarily.

* **No rereads and raw reports only:** impossible, even adaptive with access to every named raw gap. Two legal inputs with different integer seeds disagree on just two raw sites. The same intermediate word is one wrong report away from both, and giving its coordinate answers makes every adaptive transcript identical.
* **One added checksum and no rereads:** exactly **11 raw reads and a three-symbol checksum** suffice and are necessary for worst-case integer seed identification. One binary checksum cannot work, even nonlinear.
* **Raw reports with rereads, fixed bank:** the sharp budget is **16** for worst-case seed identification. For certification centered on the actual observed tape, the sharp fixed-bank budget is **12**; alternatively eight named raw reads and one aggregate parity bit suffice without rereads.

## Distance-two graph

Use active sites numbered 0 through 10 in the order of the pinned decision table, grouped \(3+3+3+2\) at base indices 149678, 149685, 202315, 224658. The live masks are \((4,2,1)\), \((4,2,1)\), \((6,5,3)\), \((2,1)\) in the four blocks. The output labels are \(ABC/BBB/BBD\) on the first two blocks and \(ABB\), \(AB\) on the last two. A pair of states with different output is a constraint: the corresponding reports must differ in at least three places. Enumerating the 54 states gives **123** unordered different-output pairs at raw distance two. Their supports are the nine edges
\[
01,\ 02,\ 12,\quad 34,\ 35,\ 45,\quad 67,\ 68,\quad 9\,10 .
\]
Every other different-output support contains one of these edges (enumeration below). Other raw coordinates can be fixed in these examples. They also cannot help with the upper bound because the output is constant on the inactive sections.

With at most one aggregate symbol, both raw sites of every distance-two edge must be read, or the report distance cannot reach three. This forces all 11 sites. On a distance-two edge, the change swaps one upper bit for one lower bit inside an active block. Thus the checksum
\[
\sum_i c_i b_i\pmod3,\qquad c=(0,1,2;\ 0,1,2;\ 0,1,2;\ 0,1)
\]
changes on every such edge. Larger raw distances are already at least three. This proves sufficiency even if the checksum itself can be the wrong report. To see that a single binary checksum fails even if it is nonlinear, fix the second block at its third choice and fix the last two blocks. Varying the first block gives three inputs with pairwise raw distance two and pairwise different outputs \(C,B,D\), so all three checksum symbols must be distinct. This checksum is an **extra aggregate observation**, not something recoverable at zero cost from the possibly corrupt raw reports.

With rereads, assign multiplicity \(m_i\) to site \(i\). Every listed edge must have endpoint multiplicity sum at least three; that condition also suffices by support containment. Each triangle costs at least five, attained by \((1,2,2)\), while the two-edge star and the detached pair each cost three. The sum is 16. For the actual observed tape the [four minimal bad supports](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md) form a disjoint matching, so they cost 12. With one aggregate parity bit, take the eight physical endpoints and the XOR of one upper bit from each pair. A bad tape with distance exactly two on those eight sites must change both endpoints of a single forbidden pair, so the checksum separates it. A bad tape with higher projected distance needs no checksum help. The centered task only has to certify the actual tape on transcripts within one error of its report word and avoid doing so on any wrong-seed tape.

## Exact support replay


```js
const R=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)for(let l=0;l<2;l++)
 R.push({b:[4,2,1][i]+8*[4,2,1][j]+64*[6,5,3][k]+512*[2,1][l],
         y:["ABC","BBB","BBD"][i][j]+"ABB"[k]+"AB"[l]});
const pop=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const w=[0,1,2,0,1,2,0,1,2,0,1],sum=b=>w.reduce((s,v,i)=>s+v*(b>>i&1),0)%3;
const D=new Set;let n=0,min=99;
for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
 const a=R[i],b=R[j];if(a.y===b.y)continue;
 const d=a.b^b.b;D.add(d);n+=+(pop(d)===2);min=Math.min(min,pop(d)+(sum(a.b)!==sum(b.b)));
}
const E=[...D].filter(m=>![...D].some(n=>n!==m&&(n&m)===n)).sort((a,b)=>a-b);
if(R.length!==54||n!==123||min!==3||E.join()!=="3,5,6,24,40,48,192,320,1536")throw Error("frontier");
```

This is a finite seed readout guarantee, not a prime adjacency bound.
