# A nested interval bank cannot be geometrically cheapest at every deadline

For [Shannon’s fixed 25 signed cuts and the specified Ferrers lifetimes](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-gilbreath-nested-interval-bank-ferrers-count-shortest-pairing.md), every eligible pairing attains the same sharp **number** of checks on every plateau. The geometry is different. Charge the sum of rank spans of the intervals still retained at row d (the negative cut’s drop depth is strictly greater than d). Choose the bank once, with the three unmatched cuts checked by unit neutral intervals.

Among the 13,547,520 possible banks:
- **No bank** minimizes the retained span at every deadline. The eight banks with the shortest full span all fail at row 88; only four of them survive even the row-84 optimum.
- The smallest possible **maximum additive excess** over the individual deadline minima is **45,613 ranks**, attained by **40** banks.
- If the full span is forced to be the shortest possible (267,128), the best worst excess is larger, **50,722 ranks**, attained by four of the eight shortest banks.

The minimum-excess example below has assignment indices ((0,1,2,7,4,5,11,8,12,9,13)) in the pinned P,N order. It pays 277,153 ranks for the full bank, so it deliberately gives up the length optimum in exchange for a smaller across-deadline loss. The retained span is not the sum of the longest intervals; the [simultaneously optimal length majorization](https://github.com/eliottcassidy2000/math/blob/11fb46fb054747201203c692361df6fd29/research/gilbreath-ferrers-convex-span-and-first-prefix-tradeoff.md) concerns the latter.

| Row | Individual minimum | One minimax bank |
| ---: | ---: | ---: |
| 80 | 267,128 | 277,153 |
| 84 | 257,503 | 267,528 |
| 88 | 211,539 | 256,434 |
| 90 | 165,237 | 200,799 |
| 92 | 165,233 | 165,236 |
| 94 | 165,232 | 165,235 |
| 96 | 165,230 | 165,230 |
| 97 | 120,587 | 165,229 |
| 114 | 74,973 | 120,586 |
| 116 | 74,972 | 74,972 |

**Exact enumeration.** Assign every positive once to an eligible unoccupied negative. On each negative store its paired span or its unmatched default of one. The negatives are in decreasing drop order, so a row’s retained cost is the prefix sum of precisely the active entries. Enumerating the Ferrers choices obtains the individual minima in the table; the second pass minimizes the maximum excess. It also counts the ties and the minimum when the row-80 cost is imposed. There is no arithmetic inference about prime gaps beyond the inherited finite signed schedule.

```js
function analyze(){
const P=[[149687,118],[104065,110],[157674,97],[225278,89],[104077,86],[235563,85],[161445,84],[126171,83],[163628,81],[225970,81],[225965,81]];
const N=[[224659,128],[149679,116],[202317,114],[31554,97],[104073,96],[235564,96],[141332,94],[189715,92],[100985,90],[256419,90],[99445,88],[152542,88],[161438,88],[235590,84]];
const M=P.map(([p,d])=>N.flatMap(([n,e],j)=>e>=d?[[j,Math.abs(p-n)]]:[])), U=N.map(()=>1),A=P.map(()=>0);
const stages=[80,84,88,90,92,94,96,97,114,116],cut=stages.map(d=>N.filter(x=>x[1]>d).length);
const optimum=[267128,257503,211539,165237,165233,165232,165230,120587,74973,74972];
let min=1e9,nMin=0,paths=[],timelineMin=[],counts=[],total=0,first=[...optimum],hitsByRow=stages.map(()=>0),minFull=1e9,nFull=0,exFull=null;
function dfs(i,m){
 if(i===M.length){
  total++;let s=0,worst=0,val=[],d=stages.length-1,nZero=0;
  for(let j=0;j<U.length;j++){s+=U[j];while(d>=0&&cut[d]===j+1){val[d]=s;worst=Math.max(worst,s-optimum[d]);if(s===optimum[d]){nZero++;hitsByRow[d]++;}d--;}}
  if(worst<min){min=worst;nMin=0;paths=[];}
  if(worst===min){nMin++;if(paths.length<32)paths.push([A.slice(),val]);}
  if(s===optimum[0]){if(worst<minFull){minFull=worst;nFull=0;exFull=[A.slice(),val];}if(worst===minFull)nFull++;}
  counts[nZero]=(counts[nZero]??0)+1;
  return;
 }
 for(let [j,v] of M[i])if(!(m>>j&1)){A[i]=j;U[j]=v;dfs(i+1,m|1<<j);U[j]=1;}
}
dfs(0,0);
return {stages,optimum,min,nMin,paths,tie:hitsByRow,counts,total,minFull,nFull,exFull};
}
const result=analyze();
if(result.total!==13547520||result.min!==45613||result.nMin!==40||
 result.minFull!==50722||result.nFull!==4)throw Error("regret frontier");
console.log(result);
```
