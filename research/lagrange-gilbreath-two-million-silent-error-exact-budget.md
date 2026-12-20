# A wrong report costs twice an erasure on the two-million-gap mixed certificate

**FINITE-EXACT.** Keep the ten inherited tests and coarse observations intact. Use only fixed, nonadaptive added raw magnitude reports and added wheel-test results, and require a certificate of the true binary row 161 on the reference tape, while rejecting every bad tape. A silent wrong report may be in either category. Wheel tests can be used at most once per prime; raw reports may be repeated when explicitly allowed. This is not identification of every possible integer row, and it does not price interval sums or checksums.

The [six joint disagreement clauses](https://github.com/eliottcassidy2000/math/blob/ed0546eeaab5672ce11570509671b82853e209f0/research/cauchy-gilbreath-two-million-joint-prime-raw-erasure-frontier.md) are enough. Demand at least (2e+1) hits per clause for (e) silently wrong answers, counting repeated raw queries by multiplicity. This is necessary because if the true and a bad report vector are within (2e), their radius-(e) Hamming balls intersect. It is sufficient by accepting exactly the radius-(e) ball around the true reports. The guarantee is acceptance on all corrupted reports of the true tape, and rejection of all corrupted reports of *bad tapes*. No promise is made about accepting another good tape whose raw report vector differs from the reference.

## Sharp budgets for every number of silent errors

Write (h=2e+1), with (e\ge1).
- Pure raw reports with rereads need exactly (4h=8e+4). Four clauses have disjoint raw supports, and an ordinary four-read cover repeated (h) times attains the bound.
- Mixed reports with rereads need exactly (4h-1=8e+3), already at prime cap 11. Use the test at 11 once, report gaps 1094423 and 1319945 each (h) times, and report gaps 1319942 and 1319932 each (h-1) times. The four clauses from the lower bound are disjoint even as mixed sets except for 11 shared by two of them, which saves at most one report. The displayed bank covers the two other clauses as well.
- Without rereads one silent error is correctable with **11 instruments**, and the least possible prime ceiling is **151**. An optimal bank uses tests 11, 61, 151 and gaps 1094423, 1094424, 1319932, 1319935, 1319942, 1319943, 1319944, 1319945. The clause for gaps 1094423 and 1094424 has no third instrument below that ceiling. Two silent errors are impossible without rereads under the 1409 cap because this clause has only three instruments.

At cap 1409 and one silent error, the Pareto frontier *without rereads* is ((3,8),(4,7),(5,6)), with 1, 6, and 3 optimal banks respectively. *With raw rereads* the frontier is ((0,12),(1,10),(2,9),(3,8),(4,7),(5,6)). The enumeration below is just for the Pareto refinement; the total-count bound above uses four clauses. The erasure frontier from Cauchy is distinct: it needs two hits, not three.

```js
const C=[[1094423,1094424,-151],[1319944,1319945,-61],[1319942,1319943,-11],[1319942,1319945,-11,-23,-61],[1319932,1319935,-11,-17,-53,-521],[1319942,1319946,-11,-23,-31,-53,-61,-409]];
function frontier(C,r,repeat){const U=[...new Set(C.flat())].sort((a,b)=>a-b),K=U.map(u=>C.map((c,i)=>c.includes(u)?i:-1).filter(i=>i>=0)),V=new Uint8Array(C.length),W=[],min=new Map(),caps=U.map(a=>a<0?1:repeat?r:1),rem=Array.from({length:U.length+1},()=>Array(C.length).fill(0));
 for(let i=U.length-1;i>=0;i--){rem[i]=rem[i+1].slice();for(let j of K[i])rem[i][j]+=caps[i];}
 function go(i,p,q){
  if((min.get(p)?.q??Infinity)<q||V.some((x,j)=>x+rem[i][j]<r))return;
  if(i===U.length){let o=min.get(p);if(!o||q<o.q)min.set(p,{p,q,n:1,bank:W.slice()});else o.n++;return}
  for(let l=0;l<=caps[i];l++){go(i+1,p+(U[i]<0?l:0),q+(U[i]>0?l:0));if(l!==caps[i]){for(let j of K[i])V[j]++;W.push(U[i])}}
  for(let j of K[i])V[j]-=caps[i];W.length-=caps[i];
 }
 go(0,0,0);let b=Infinity;return [...min.values()].sort((a,b)=>a.p-b.p).filter(o=>o.q<b&&(b=o.q,true));}
const P=a=>JSON.stringify(a.map(x=>[x.p,x.q,x.n]));
if(P(frontier(C,3,false))!=="[[3,8,1],[4,7,6],[5,6,3]]")throw Error("distinct");
if(P(frontier(C,3,true))!=="[[0,12,64],[1,10,48],[2,9,228],[3,8,376],[4,7,262],[5,6,66]]")throw Error("rereads");
```
