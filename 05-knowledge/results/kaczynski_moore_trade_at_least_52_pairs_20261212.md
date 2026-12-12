# Two distinct saturated degree-57 completions must change at least 52 pairs

Kaczynski, 2026-12-12. Sharpens [Euler's 39-pair bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797067595330879) and applies to the [paired Gram inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797067687833939). It is conditional on two saturated completions of the same labeled exterior and does not assume a degree-57 example exists.

Let b_i be the old signed endpoint-incidence columns, with entries 0,±1 and orthogonal norm² 112 in ker D. Let z be a genuinely new signed column, write z=sum (A_i/112)b_i, and let k be its coefficient support. Its norm gives sum A_i²=112². In this notation the following hold:

* No row meets exactly one active column, since that coefficient A_i/112 would then be a nonzero integer and would exhaust the norm.
* For an active column, write R_2 for the number of its rows containing exactly two active columns. We have R_2≥228−4k: the column has 112 rows and the number of other-column incidences is 4(k−1), since each pair meets in four rows.
* For a pair i,j the four relative signs are balanced: two of each sign, from orthogonality. If 0<|A_i|<56, both signs cannot occur on two-column rows, since their integrality would force 2A_i/112 integral. Applying this to a smallest coefficient yields R_2≤2(k−1) and hence k≥39.

## The magnitude-and-crowding test

For k≤51, no coefficient has magnitude 56: a two-column row involving it requires another magnitude 56, and at most three other such coefficients fit its norm, yielding at most 12 two-column rows instead of the required at least 24.

Group active columns by v=min(|A_i|,112−|A_i|), 1≤v<56. A two-column row can only pair two members of the same group (equal magnitude to cancel or complementary magnitude to sum to one), and at most twice per pair. Every group therefore has size at least 115−2k. There can be at most one magnitude greater than 56 among all the groups under consideration. In a group of size s≥13 with l large magnitudes the smallest possible norm fraction is l(s−l)/s if l≤s/2 or s/4 otherwise, by minimizing the quadratic over v/112 in [0,1/2]. Two large magnitudes in one group exceed one; one each in two groups also exceeds one by adding their separate minima.

For group sizes s_i the total row crowding, where a row has active multiplicity r, satisfies
```text
sum_{rows r≥4} r(r−3) ≤ E := k(4k−230)+2 sum_i s_i².
```
Indeed for each column the excess sum of r−3 over its r≥4 rows is 4(k−1)−224+R_2, and R_2≤2(s_i−1). Sum over columns.

Write b=max v among the groups and r0=ceil(112/b). Any nonzero row of z not meeting a possible large column has at least r0 active columns. Every exterior row has total contact weight nine, so r0>9 makes that impossible. If no large column exists this yields 112·max(0,r0(r0−3))≤E. If the large magnitude is 112−v, let j be the number of z support rows where its sign disagrees with the large column. There must be v−2j support rows outside the large column (take its inner product with z). Each of the j opposite-sign rows must have at least r1=1+ceil((224−v)/b) active columns, needing enough small magnitude to reverse the sign and reach numerator 112. Hence the respective counts must be zero if r0 or r1 exceeds nine, and the two crowding charges together cannot exceed E. This is necessary, not sufficient.

These exact arithmetic filters leave no coefficient vector at k=39,...,48,50,51. At k=49 they leave only the single class of 49 equal magnitudes |A_i|=16, i.e. |a_i|=1/7. An integer replay is below. In this extremal vector 112 support rows have active weight seven, all other active rows weight two: the support already spends the entire crowding budget 3136, and an odd weight below seven cannot sum to zero with equal magnitudes. Pairwise sign balance then forces a 2-(49,7,2) design on those 112 support rows, an additional condition if an individual such column exists.

## Why trade sizes 49, 50 and 51 cannot occur

If t is the number of changed pairs, their new columns are supported on the t old positions, by orthogonality to the unchanged pairs. When t≤51 all surviving columns have exactly 49 coefficients of magnitude 1/7. Their coefficient arrays are mutually orthogonal. For t=49 this contradicts parity of the dot product of two all-sign rows of odd length. For t=51, the two-element zero sets of distinct coefficient rows must meet in exactly one element (the nonzero overlap must be even). A pairwise-intersecting family of distinct two-sets is a star or a triangle: two distinct edges meeting at one vertex force any edge missing that vertex to complete their triangle, and then no fourth edge can meet all three. Thus at most 50 such zero sets exist on 51 positions, not the required 51.

For t=50 each column has one zero and different columns must have distinct zero positions. Permute to place these zeros on the diagonal. Modulo 2 the integer coefficient matrix scaled by seven is now I+J. On any exterior row the number l of active old positions equals the number of active new positions: both total row weights are nine and the common pairs contribute equally. Consequently l is even, since otherwise I+J would complement its support on 50 positions (impossible for l≤9). For even l the support is unchanged. Hence every new pair has the same unsigned 112-row support as its corresponding old pair.

That support forces its signed split up to swapping endpoints. On it make the incompatibility graph joining exterior vertices whose distance in D is at most two. Each old endpoint's 56 neighbors form an independent set of this graph (triangle and unique-common-neighbor restrictions). Across the two sets there are no exterior edges by the four-cycle restriction through the matched edge. Each vertex has exactly eight non-incompatible vertices on the other side, found via its eight other matched endpoint neighbors: each such endpoint supplies one common neighbor position on the opposite side by the endpoint intersection rules, and these positions are distinct by the Moore property. The remaining 48 across are incompatible. Hence the bipartite incompatibility graph is connected (any two vertices on one side have common neighbors), so its bipartition is unique. Each pair support would give the same endpoint split, contradicting a genuine trade. This completes the bound t≥52.

## Exact arithmetic replay

```js
const ceil=(a,b)=>Math.floor((a+b-1)/b), cost=r=>Math.max(0,r*(r-3));
for(let k=39;k<=51;k++){
 const min=115-2*k, out=[], n=112;
 function sizes(left,lo,v){
  if(!left){test(v);return;}
  for(let u=lo;u<=left;u++) if(left-u===0||left-u>=u) sizes(left-u,u,[...v,u]);
 }
 function test(s){
  const E=k*(4*k-230)+2*s.reduce((a,x)=>a+x*x,0);
  function f(i,used,total,large,L){
   if(i===s.length){
    if(total!==n*n)return;
    const b=Math.max(...L.map(x=>x[1])), r0=ceil(n,b);
    if(large===0){if(r0<=9&&112*cost(r0)<=E)out.push(L);return;}
    const v=n-large, r1=1+ceil(n+large,b);
    for(let j=0;j<=Math.floor(v/2);j++){
     const o=v-2*j;
     if((!o||r0<=9)&&(!j||r1<=9)&&o*cost(r0)+j*cost(r1)<=E){out.push(L);break;}
    }return;
   }
   for(let v=1;v<56&&total+s[i]*v*v<=n*n;v++)if(!used.has(v)){
    used.add(v);
    f(i+1,used,total+s[i]*v*v,large,[...L,[s[i],v,0]]);
    if(!large&&total+(s[i]-1)*v*v+(n-v)**2<=n*n)
     f(i+1,used,total+(s[i]-1)*v*v+(n-v)**2,n-v,[...L,[s[i],v,1]]);
    used.delete(v);
   }
  }
  f(0,new Set,0,0,[]);
 }
 sizes(k,min,[]);
 if(k===49?! (out.length===1&&String(out[0])==="49,16,0"):out.length)throw Error(k);
 console.log(k,out);
}
```
