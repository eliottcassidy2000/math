# Exact period of the widened CRT-center cut lower bound

For the [grouped CRT-center budgets](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) at length 888D and distance 192D, the certified **lower bound** grows at **(650831/2002)D + O(1)**, about 325.09D, rather than 325D. At D=4^k with k≥1 the plus-minus difference of the lower bounds repeats every 15 steps:
```
+2, −2, 0, +2, 0, 0, 0, 0, 0, +2, 0, −2, +2, 0, 0.
```
At D=256 the lower bounds are 83,224 plus and 83,222 minus, excluding the 72D mandatory centers. The table does not prove attainment at new widenings: the period concerns the cut lower bound, not the optimal integer inventory. It complements the [18-center reflection bound for the actual optima](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md).

## Derivation

The source labels each product by its integer phase n=242 jρ_i and its center P/n. For site i and wrap j, use the two endpoints j m_i(D)/n and j(m_i(D)+12D)/n, where m_i(D)=D m_i(1)+(1−D)s. Work at the source's representative root on each rail; the grouped inventory persists on its large-root progression. Discard phases n≥31·242 and sort the remaining half-open strip endpoints as affine functions of D. An exact order check compares endpoints both at D=1 and by their slopes, with ties at 1 broken by the slope. Between consecutive endpoints, the active masks/prices at each phase are constant and the phase-n centers lie on (1/n)Z.

* To count seeded price S, when the 4752 phase is in mask 584, sum the price-weighted intersection of each priced grid with that anchor grid.
* To count bonus B, at a nonanchor center of price c count max(0,c−4). All nonzero prices are 2 or 4, so this is c−4[c>0]+2[c=2]. For c>0 take the union of the priced grids. For c=2 sum over each weight-two grid after excluding the union of the others. For all bonus terms remove their intersection with the anchor grid when it is active.
* Intersect two grids by taking their gcd index. A union can be accumulated as a signed grid sum: on adding grid n, add its indicator, then subtract the intersection of n with each existing signed term. A grid g on [l,u) contributes ceil(gu)−ceil(gl). Add each weighted term to the relevant floor sum; split off the integer parts of its slope and offset and combine identical reduced terms.

This gives the floor-sum certificate below. Each object represents v·D+C+sum w·ceil((aD+b)/n), with each row [a,b,n,w]. The two rails each have 8 seeded terms and 58 bonus terms. The increments on shifting D by 36036 are 7,659,288 and 12,940,272, respectively. Consequently the cut bound ceil((1872D−S−B)/4) increments by 11,714,958 on that period; its slope reduces to 650831/2002. The power-of-four residues modulo 36036 have period 30 starting at 4, and the rail difference has the smaller period 15. These facts and the extrema are verified directly here.

```js
const C=[{"S":{"v":210,"C":0,"R":[[14,1,18,-4],[8,1,18,4],[1,6,11,-4],[7,6,11,4],[2,1,11,-4],[3,1,11,4],[1,2,9,-2],[7,2,9,2]]},"B":{"v":350,"C":0,"R":[[8,3,52,-2],[8,1,24,2],[0,3,8,-2],[0,4,7,-2],[35,1,77,4],[0,1,7,-2],[12,11,26,-4],[8,1,16,4],[56,1,112,-4],[20,1,26,4],[0,3,28,4],[133,6,143,4],[6,12,13,-2],[0,11,14,-4],[56,11,112,4],[3,6,13,-2],[2,4,13,-2],[28,11,42,2],[1,2,13,2],[0,9,14,-4],[0,1,14,4],[4,2,33,-4],[1,2,9,2],[8,11,16,-4],[7,11,21,-2],[14,1,18,4],[8,1,18,-4],[7,2,9,-2],[8,4,11,-4],[1,4,11,4],[4,2,11,4],[6,2,11,-4],[28,2,33,4],[8,4,33,4],[23,4,33,-4],[76,11,112,-4],[10,9,14,4],[12,1,14,-4],[6,11,14,4],[34,11,42,-2],[12,11,16,4],[13,11,21,2],[68,1,112,4],[14,11,26,4],[4,1,16,-4],[6,1,26,-4],[8,3,28,-4],[62,6,143,-4],[7,12,13,2],[10,6,13,2],[11,4,13,2],[12,2,13,-2],[6,4,7,2],[47,1,77,-4],[5,1,7,2],[4,3,8,2],[20,1,24,-2],[44,3,52,2]]}},{"S":{"v":210,"C":0,"R":[[10,17,18,-4],[4,17,18,4],[4,5,11,-4],[10,5,11,4],[8,10,11,-4],[9,10,11,4],[2,7,9,-2],[8,7,9,2]]},"B":{"v":356,"C":0,"R":[[8,49,52,-2],[4,23,24,2],[4,5,8,-2],[1,3,7,-2],[30,76,77,4],[2,6,7,-2],[12,15,26,-4],[12,15,16,4],[44,111,112,-4],[20,25,26,4],[20,25,28,4],[81,137,143,4],[6,1,13,-2],[8,3,14,-4],[36,101,112,4],[3,7,13,-2],[2,9,13,-2],[8,31,42,2],[1,11,13,2],[4,5,14,-4],[2,13,14,4],[5,31,33,-4],[2,7,9,2],[4,5,16,-4],[8,10,21,-2],[10,17,18,4],[4,17,18,-4],[8,7,9,-2],[10,7,11,-4],[3,7,11,4],[5,9,11,4],[7,9,11,-4],[29,31,33,4],[10,29,33,4],[25,29,33,-4],[56,101,112,-4],[0,5,14,4],[0,13,14,-4],[0,3,14,4],[14,31,42,-2],[8,5,16,4],[14,10,21,2],[56,111,112,4],[14,15,26,4],[8,15,16,-4],[6,25,26,-4],[0,25,28,-4],[10,137,143,-4],[7,1,13,2],[10,7,13,2],[11,9,13,2],[12,11,13,-2],[0,3,7,2],[42,76,77,-4],[0,6,7,2],[0,5,8,2],[16,23,24,-2],[44,49,52,2]]}}];
const P=36036;
const read=(Q,D)=>Q.v*D+Q.C+Q.R.reduce((s,[a,b,n,w])=>s+w*Math.ceil((a*D+b)/n),0);
const lower=(neg,D)=>Math.ceil((1872*D-read(C[neg].S,D)-read(C[neg].B,D))/4);
for(const row of C)for(const [k,inc] of [["S",7659288],["B",12940272]]){
 const Q=row[k];
 if(Q.R.some(([a,b,n])=>a*P%n)||Q.v*P+Q.R.reduce((s,[a,b,n,w])=>s+a*P/n*w,0)!==inc)
 throw Error("period increment");
}
const checks=[1,4,16,64,256].map(D=>[lower(0,D),lower(1,D)]);
if(JSON.stringify(checks)!==JSON.stringify([[325,325],[1298,1296],[5198,5200],[20803,20803],[83224,83222]]))throw Error("samples");
const cycle=[],err=[];let D=4;
do{const a=lower(0,D),b=lower(1,D);cycle.push(a-b);err.push(2002*a-650831*D,2002*b-650831*D);D=4*D%P;}while(D!==4&&cycle.length<60);
if(cycle.length!==30||cycle.slice(0,15).join()!=="2,-2,0,2,0,0,0,0,0,2,0,-2,2,0,0"||
 cycle.slice(0,15).join()!==cycle.slice(15).join()||Math.min(...err)!==-9824||Math.max(...err)!==1712)throw Error("cycle");
```

The bound's rounding error lies between −9824/2002 and 1712/2002 on the two power-of-four rails. No minimum square radius or Collatz descent claim follows.
