# Nine adaptive additions are optimal for the 27/127 bank with one wrong report

At the [151-site coprime cutoff](https://github.com/eliottcassidy2000/math/blob/e1506dd325c520ede9d12f18705f45ed9af438c2/research/gilbreath-two-width-palindromic-prefix-cutoff-27-127.md) retain all width-27 and width-127 overlap queries. To recover the **full row** with at most one arbitrary wrong answer, the sharp number of additional adaptive queries is **nine**. This improves the ten-query upper bound from the [global cycle construction](https://github.com/eliottcassidy2000/math/blob/580064942937650d616fb029f7fa29d0457d71c2/research/gilbreath-two-width-cutoff-one-wrong-report-fixed-budget.md); the fixed optimum is still 78.

## Nine suffice

The starting prefix graph has two paths, with 96 and 56 vertices, respectively. To count them, label the 152 prefix vertices from 0 through 151 and fold each width-27 path onto one residue. Join residue j to j+127 mod 27 for j=0,…,24. The resulting residue components have 17 and 10 classes; expanding each class to its five or six prefix vertices gives 96 and 56.

Close the longer path into its own cycle first. If this reports a nonzero discrepancy, the error lies among the 96 cycle edges; seven interval queries locate it by [arc binary search](https://github.com/eliottcassidy2000/abstract-structures/blob/80fb1f585929cc23ddf3f6362b292ff77c5fb71e/abstract-concepts/gilbreath-adaptive-third-width-series-class.md). The error has been spent, so one cross-path report fixes the relative offset. Total: 1+7+1=9. If the longer cycle is clean, close the shorter path. A nonzero discrepancy costs six more probes and one cross-path report, for 2+6+1=9. If both cycles are clean, all within-path differences are exact, and three distinct cross-path reports suffice by majority. These branches all produce the full row.

## Eight cannot suffice

Follow the transcript with all prefix values and reported differences zero. There are initially two components and 150 original edges, all bridges. The first query joining the components creates a bridge, not a cycle. By the end every original edge must stop being a bridge: otherwise shifting the values on one side creates a genuinely different row with the same transcript using one wrong report.

Consider addition number r, on the zero transcript, that closes a cycle. Let l be the number of *original* bridges that cease to be bridges at this step. They lie in order on the bridge path joining the queried endpoints (contract the old bridgeless blocks). There is a transcript agreeing with the zero transcript up to that query but returning a fixed nonzero value there, with l+1 distinct candidate full rows: either that new report is wrong and the true row is zero, or one of the l old bridges was the one wrong report. In the latter case set a constant nonzero shift on the shore of the old bridge containing one chosen query endpoint. Then all earlier reports except the very one at that bridge agree with the true row, and the new query has the same nonzero value for each choice.

The only error has been spent. Across these candidates any future query inside the affected component has at most two possible values: membership of its endpoints in the shifted shores is nested along the ordered bridge path, so the difference is either zero or one fixed signed shift. If the two initial components are still disconnected, any future full-row decoder also needs the first query crossing them. Its response can be made identical for all surviving candidates by choosing the otherwise free offset of the unaffected component at that query. Afterwards, vertices of that other component all share the indicator of the affected vertex used in the cross query, so the remaining queries still have at most two branches. Thus a successful q-query strategy satisfies
```
l+1 ≤ 2^(q-r-I),
I=1 if the components are still disconnected at query r, else 0.
```

On the zero transcript delete the index of the first cross query from the numbering. The remaining indices s range from 1 to q−1. Before crossing, s=r and I=1; afterwards s=r−1 and I=0. In either case l≤2^(q−s−1)−1. Summing this bound for q=8 allows at most (63+31+15+7+3+1+0)=120 original bridges to be covered, less than 150. This proves necessity. The lower bound is for full-row recovery, not for one scalar Pascal target, and concerns overlap registers, not consecutive-prime behavior.

Component check:
```js
const p=Array.from({length:152},(_,j)=>j);
const f=x=>p[x]===x?x:p[x]=f(p[x]);
for(const w of [27,127])for(let j=0;j+w<=151;j++)p[f(j+w)]=f(j);
const m={};for(let j=0;j<=151;j++)m[f(j)]=(m[f(j)]||0)+1;
if(JSON.stringify(Object.values(m).sort((a,b)=>a-b))!=="[56,96]")throw Error(m);
```
