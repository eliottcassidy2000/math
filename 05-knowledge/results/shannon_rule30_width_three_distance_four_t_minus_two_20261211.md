# Width three at distance 4t−2: exact budget and all optimal banks

In the [literal repeated arc model](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_rule30_thin_border_exact_three_and_finite_core_20261211.md), with exact degree syndrome, the unknown graph is (K_{m+3,m+3}) less the old (m\times m) rectangle. Minimum weighted simple cycle length is decoding distance. The [distance 4t and 4t−1 formulas](https://app.slack.com/archives/C0CR5PHT4LR/p1796971930857499) leave another residue class. For every m≥1,t≥1 the exact optimum is

    B₃(m,4t−2)=t(6m+9)−2m−4.

If m≥2 the optimal bank is unique up to the choice of a new row r and new column c. Read every edge t times, except read the two disjoint stars centered at r and c one fewer time, leaving their mutual edge unchanged. At m=1 there is one extra optimum: give the discount to the two old stars instead. Thus there are 9 labelled optima for every m≥2 and 10 at m=1.

## Signed discounts

Write x=t−w on each edge. These are arbitrary integers bounded above by t, not restricted to zero and one. Each legal four-cycle has total discount at most 2. If two rows share the three new columns and their coordinatewise sum is z, then any pair of coordinates of z sums to at most 2. In particular sum(z)≤3, and equality forces z=(1,1,1). The same holds for columns.

Let T be the sum of discounts on the 3-by-3 center and D the greatest total of any old row or column. Within each arm every pair of old totals sums to at most 3. Each arm has at most one old vertex with total at least 2, and therefore arm totals are at most m+max(0,D−1).

* **D≥3.** Each central row, or each central column according to the maximizing arm, weighs at most 3−D. Thus T≤9−3D, and total discount is at most 2m+7−D≤2m+4. If m≥2 the maximizing arm's other m−1 vertices weigh at most zero, making the bound strict. At m=1 equality needs D=3, both arms of total 3, and center total zero. Comparing each maximizing arm against the center forces all central row sums and column sums to be zero, and their pair vectors to be all ones. Thus the central rows are identical, the center is zero, and both arms are all ones.
* **D≤2.** Each arm weighs at most m+1. Any central pair of row totals sums to at most 3, so T≤4. At T=4 the central row and column profiles are both (2,1,1). Comparing the row or column of total 2 against an arm forces all old totals ≤1, giving 2m+4. At T≤2 the trivial arm bounds suffice. At T=3, if one arm has a row of total 2 then all central comparison rows have total 1 and must be identical, because each adds to that arm row to give (1,1,1). Some column then has total ≥3 and forces every old column total ≤0. Thus the combined discount is at most m+4<2m+4 for m≥1. The transpose handles the other arm. With neither exceptional arm the total is only 2m+3.

## Rigidity

At T=2, equality would require one arm row and one arm column of total 2. Both central margin profiles must be (1,1,0). After relabeling the first two rows are identical and the first two columns identical, for the same saturated pair reason. The center and exceptional old row have the form

    k      k      1−2k
    k      k      1−2k            x=(1−k,1−k,2k).
    1−2k   1−2k   4k−2

Comparing x with the bottom row requires 4−6k≤2 and 3k≤2. No integer k satisfies both. At T<2 equality is already impossible.

At T=4 every old total is exactly 1. Let the row and column totals of the center be r_i,c_j. The complementary 2-by-2 rectangle gives 4−r_i−c_j+x_ij≤2. Thus entries at low-row/low-column vanish or are negative, and off-diagonal entries in each low row at the high column are at most 1. Each low row must therefore have 1 at that high column and zeros elsewhere. The transposed argument gives the high-row entries, and the high-high entry is zero. Comparing its high rows and columns to the arms forces each arm to aim only at that high index, exactly the two stars claimed.

The constructions meet all cycle constraints, not just the squares. Three discounts on a four-cycle would give a three-edge path inside a union of disjoint stars. Any longer simple cycle meets each star center at most once and thereby has at most four discounts. Its weight is ≥6t−4≥4t−2. The new-center construction also gives the upper bound t(2sm+s²)−2m−2s+2 at every width s≥2, without an optimality claim at those other widths.

## Replay

Checks the shortest weighted cycle and exact cost of 192 constructions. Exhausts all binary discount masks at m=1,2 against the square inequalities, obtaining exactly 10 and 9 extremizers, respectively. The proof handles unbounded signed discounts and all m,t.

```js
function check(ok){if(!ok)throw Error("double-star certificate");}
function graph(m){
 const n=m+3,E=[],I=Array.from({length:n},()=>Array(n).fill(-1)),cycles=[];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i<3||j<3){I[i][j]=E.length;E.push([i,j]);}
 for(let i=0;i<n;i++)for(let x=i+1;x<n;x++)for(let j=0;j<n;j++)for(let y=j+1;y<n;y++){
  const e=[I[i][j],I[i][y],I[x][j],I[x][y]];
  if(e.every(k=>k>=0))cycles.push(e.reduce((w,k)=>w|(1<<k),0));
 }
 return {n,E,cycles};
}
function distance(n,E,w){
 const G=Array.from({length:2*n},()=>[]);
 E.forEach(([i,j],k)=>{G[i].push([n+j,k]);G[n+j].push([i,k]);});
 let best=Infinity;
 E.forEach(([u,j],e)=>{
  const v=n+j,d=G.map(()=>Infinity),visited=G.map(()=>false);d[u]=0;
  for(;;){
   let a=-1;
   for(let k=0;k<d.length;k++)if(!visited[k]&&d[k]<Infinity&&(a<0||d[k]<d[a]))a=k;
   if(a<0)break;
   if(a===v){best=Math.min(best,w[e]+d[a]);break;}
   visited[a]=true;
   for(const [b,k] of G[a])if(k!==e)d[b]=Math.min(d[b],d[a]+w[k]);
  }
 });
 return best;
}
let constructions=0;
for(let m=1;m<=16;m++)for(let t=1;t<=12;t++){
 const {n,E}=graph(m), weights=E.map(([i,j])=>t-Number((i===0)!==(j===0)));
 check(E.length===6*m+9);
 check(weights.reduce((s,w)=>s+w,0)===t*E.length-2*m-4);
 check(distance(n,E,weights)===4*t-2);
 constructions++;
}
const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const tally=[];
for(const m of [1,2]){
 const {E,cycles}=graph(m);let max=0,n=0;
 for(let z=0;z<2**E.length;z++){
  const k=pc(z);if(k<max)continue;
  if(cycles.some(c=>pc(c&z)>2))continue;
  if(k>max){max=k;n=0;}n++;
 }
 check(max===2*m+4);
 tally.push({m,assignments:2**E.length,max,extremizers:n});
}
check(tally[1].extremizers===9);
console.log({constructions,tally});
```
