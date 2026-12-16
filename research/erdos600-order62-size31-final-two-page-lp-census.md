# Mandatory coverage sharply reduces the two remaining size-31 pages

The [simultaneous budget for (13,18,31)](https://github.com/eliottcassidy2000/math/blob/73e9e10e99dca8beed7c1bbf2449b044b3a0bc30/research/erdos600-order62-13-18-31-simultaneous-budget.md) applies to both open pages from the [size-31 isolation theorem](https://github.com/eliottcassidy2000/math/blob/3b50eac3f67e86b7b14bb6e8a4232fc13f6c0d44/research/erdos600-order62-size31-isolated-page-reduction.md). Here is its complete replay census at the 648-edge boundary.

| Page | Single-axis survivors | Still not excluded | Largest upper bound |
|---|---:|---:|---:|
| (14,17,31) | 3506 | 88 | 655 |
| (15,16,31) | 4352 | 404 | 666 |

The survivors for the first page use between 142 and 162 actual edges on the smaller board; those for the second have 137 or 139–165. These are exact restrictions on relaxed records, not examples of actual graphs. The improvement uses lower as well as upper row/column incidence budgets. One floating simplex chooses candidate coefficients, but valid nonnegative integer prices and the exact residual maximum certify each exclusion. The argument leaves both pages open.

## Replay

Load the definitions from the size-32 exclusion through `dual`, as in the linked (13,18,31) verifier. Include that verifier's code through the declaration of `F`, omitting its final `anchored(13,18,31,648)` call and checks. Then append this (the complete run may take several minutes):
```js
const totals=[];
for(const [a,b] of [[14,17],[15,16]]){
 records.length=0;anchored(a,b,31,648);
 const K=records.filter(w=>{
   const [a,b,c,x,U,V,E,J]=w;
   return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
 });
 const R=[];for(const w of K){
    const [score]=LP(w);if(score>648)R.push([w,score]);
 }
 const xs=[...new Set(R.map(([w])=>w[3]))];
 totals.push([a,b,K.length,R.length,Math.max(648,...R.map(z=>z[1]))]);
 const expect=a===14?Array.from({length:21},(_,i)=>142+i):[137,...Array.from({length:27},(_,i)=>139+i)];
 if(xs.join()!==expect.join())throw Error(xs);
}
if(JSON.stringify(totals)!=="[[14,17,3506,88,655],[15,16,4352,404,666]]")throw Error(JSON.stringify(totals));
```

The smaller-head branch can independently be cut back using the [adjacent exterior projection budget](https://github.com/eliottcassidy2000/math/blob/1adf599e635f60ba0ea5e35b4f4d1050f804c0b7/research/erdos600-order62-adjacent-exterior-projection-bound.md). It is a complementary filter, not an assumption about how the two isolated pages behave. Neither result claims to resolve unrestricted Erdős #600.
