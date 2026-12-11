# Exact three-stage two-error arc budget and finite-core reduction at every distance

This concerns literal repeated arc queries with the ordered degree syndrome known exactly. After omitting an old m-by-m square and adding s rows and s columns, the difference code is the binary cycle space of the bipartite border. Giving each available arc a nonnegative integer query multiplicity gives distance at least d exactly when every simple cycle has weight at least d. Define B_s(m,d) as the minimum total query multiplicity. This is the literal fixed-read model from [Cauchy's cycle-space reduction](https://github.com/eliottcassidy2000/math/commit/983c08a066e00bd00e411c4eae2289a1453a5e64) and extends [Fermat's two-stage and thin-border bounds](https://github.com/eliottcassidy2000/math/commit/2d082494f89cedf408d88d48b057a7f170b51962).

**For three skipped stages and any m >= 3, two bad replies can be corrected with exactly 10m+9 arc queries:** B_3(m,5)=10m+9. No saving is possible from zero queries or higher multiplicities, even though both are allowed.

**General finite-core theorem.** Let s>=2, h=ceil(d/2), C=binom(s,2). Put c=s*h/2 if h is even, and c=s*(h+1)/2−1 if h is odd. For every m>=C+1, B_s(m,d) is the minimum of finitely many explicit affine functions of m from cores with at most C+1 old vertices on each shore and weights in {0,...,d}. In particular B_s(m,d)=2cm+gamma_(s,d) exactly for m>(2c+1)C+d*s². The additive constant is a finite minimum over the cores with two marked regular vertices of cost c. No limit in m has to be computed.

## Exact three-stage cost

An old row or old column sees just three new vertices. Sort its three weights. A row of total less than 5 saves S_row=5−row total relative to a baseline of 5. Such a row has at least one low pair, a pair of opposite new vertices whose two weights sum to at most 2. A low pair cannot repeat among old vertices of the same arm: this would make a 4-cycle of weight at most 4. Let S_L,S_R be the sums of the positive savings in the two arms. Their actual cost is at least 10m−S_L−S_R.

The only sorted triples of total less than 5 whose saving exceeds their number of low pairs are (0,0,0), (0,0,1), and (0,0,3). This follows by listing the partitions of 0 through 4 into three nonnegative parts. The first two exhaust all three low pairs; the last has one low pair, and two occurrences cannot coexist even in different coordinate orders: testing one zero pair against the other row gives a four-cycle of weight at most 3. Hence arm saving S is at most 5. Saving 5 requires (0,0,0). Saving 4 requires (0,0,1), or (0,0,3) and two additional distinct low pairs. Saving 3 requires either all three low pairs or (0,0,3). Saving 2 requires two low pairs or (0,0,3), unless a larger-saving case already holds.

Let T be the total weight on the central 3-by-3 square. Its nine four-cycles, each edge counted four times, imply T>=ceil(45/4)=12. Old-row low pairs also constrain every central row, and symmetrically for columns. For an arm with saving S:

- S=2: two low pairs force central row sums on those two pairs >=3. In particular every central row weighs at least 3. If T<=12, there are two rows weighing at most 4. On those rows each of the two columns not shared by the pairs weighs at most 1, yielding a forbidden four-cycle. Thus T>=13. The alternative (0,0,3) already forces one central pair sum >=5 in every row.
- S=3: three low pairs force every central row total >=ceil(9/2)=5, hence T>=15. Again (0,0,3) alone forces this.
- S=4: (0,0,1) forces central pair sums at least 5,4,4, so T>=21. Otherwise (0,0,3) and the other two low pairs force 5,3,3, so T>=18.
- S=5: (0,0,0) forces all three central pair sums at least 5, so T>=24.

Taking S=max(S_L,S_R) gives T−S_L−S_R>=9 in every case. For attainment, put weight 1 on the central diagonal and 2 elsewhere. On each arm use all three permutations of (1,1,2) once, plus m−3 copies of (1,2,2). Any pair of new vertices has sum 2 in exactly one of the three first rows and at least 3 in all others. Central rows and columns each have pair sums at least 3, and central four-cycles all weigh at least 5. A cycle of length six or more has weight at least six because all present edges are positive. The construction costs 15+2[12+5(m−3)]=10m+9.

## The finite-core theorem for arbitrary distance

Call an old vertex regular if every two of its incident weights sum to at least h. Any nonregular vertex uses a pair with sum <h, and that pair cannot be used by a second nonregular vertex in the same arm, since 2(h−1)<d. There are at most C exceptions on each shore.

The least cost c of a regular row is the expression above. When h=2t, all weights t attain st; if the smallest weight is t−j with j>0, the remaining weights are at least t+j, costing at least st+(s−2)j. When h=2t+1 the minimum is attained at one t and s−1 copies of t+1; if the minimum is smaller by j, the other weights again must rise by j and the total cannot decrease. If all exceed t, the total is strictly higher than the displayed c.

**A regular row can be cloned without reducing the distance below d.** If a potential new low-weight cycle uses its clone but not the row, substitute the original. If it uses both, split at these two vertices and identify them. A connecting path of length at least four gives an actual simple cycle of the old board, since all its intermediate vertices are distinct. If both connecting paths have length two, the new four-cycle weighs twice a sum of two incident weights and hence at least 2h>=d. The same proof holds for columns and allows successive cloning of the two marked vertices.

In an optimal board with m>=C+1, select on each shore a minimum-cost regular vertex and delete the other regular vertices. The remaining feasible core has at most C exceptional vertices and one marked regular vertex on each shore. Cloning just the marked vertices to restore m cannot increase total cost. Conversely any feasible such core can be expanded, with the same distance guarantee. Arc weights exceeding d can be truncated to d without invalidating any cycle inequality. Thus enumerate cores of these bounded sizes (rectangular old parts are allowed). If a core has e_L,e_R exceptional vertices and total weight W0, with marked costs c_L,c_R, its line is
```
W0 + (m−1−e_L)c_L + (m−1−e_R)c_R .
```
Every coefficient is >=2c; line slopes equal 2c precisely when both marked costs are c. A feasible bank costing 2cm+d*s² uses regular rows of minimum cost and weight d on every central edge. Any cycle not contained in an arm uses at least one central edge. If an optimal bank lacked a cost-c regular vertex on either shore, its cost would be at least (2c+1)(m−C). The latter exceeds the explicit upper bank when m>(2c+1)C+d*s². Thereafter only the slope-2c cores are needed. This gives exact stabilization rather than only a bounded correction.

## Replay

1,200 clone tests across s=2,...,5 and d=1,...,12 (740 feasible cores), and exact distance and cost of the width-three extremizer at 31 lengths. Weighted shortest cycles are measured by deleting each edge and applying Dijkstra between its endpoints.

```js
function run(){
function minCycle(W){
  const n=W.length,m=W[0].length,N=n+m,E=Array.from({length:N},()=>[]);
  for(let i=0;i<n;i++)for(let j=0;j<m;j++)if(W[i][j]>=0){E[i].push([n+j,W[i][j]]);E[n+j].push([i,W[i][j]])}
  let out=Infinity;
  for(let a=0;a<n;a++)for(const [b,w] of E[a]){
   const d=Array(N).fill(Infinity),seen=Array(N).fill(false);d[a]=0;
   for(let t=0;t<N;t++){
    let u=-1;for(let i=0;i<N;i++)if(!seen[i]&&(u<0||d[i]<d[u]))u=i;
    if(u<0||d[u]===Infinity)break;if(u===b){out=Math.min(out,w+d[u]);break}
    seen[u]=true;for(const [v,q] of E[u])if(!((u===a&&v===b)||(u===b&&v===a)))d[v]=Math.min(d[v],q+d[u]);
   }
  }return out;
}
const power=(s,d)=>{const h=Math.ceil(d/2);return Array.from({length:s},(_,j)=>j===0?Math.floor(h/2):Math.ceil(h/2))};
function board(M,A,B){return M.map((x,i)=>[...x,...B.map(y=>y[i])]).concat(A.map(x=>[...x,...B.map(()=>-1)]))}
const cost=W=>W.flat().reduce((s,x)=>s+(x<0?0:x),0);
let clones=0,passes=0,state=167002,sharp=0;
function take(m){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>8)%m}
for(let s=2;s<=5;s++)for(let d=1;d<=12;d++)for(let k=0;k<25;k++){
 const t=power(s,d),rnd=()=>Array.from({length:s},()=>take(d+1));
 const M=Array.from({length:s},()=>k%2?rnd():Array(s).fill(d)),A=[t,k%2?rnd():t],B=[t,k%2?rnd():t];
 const x=minCycle(board(M,A,B)),y=minCycle(board(M,[...A,t],[...B,t]));
 if(x>=d&&y<d)throw Error("clone");if(x>=d)passes++;clones++;
}
for(let m=3;m<=33;m++){
 const V=Array.from({length:m},(_,i)=>Array.from({length:3},(_,j)=>i<3?(i===j?2:1):(j===0?1:2)));
 const M=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>i===j?1:2)),W=board(M,V,V);
 if(cost(W)!==10*m+9||minCycle(W)!==5)throw Error("width 3");sharp++;
}
return {clones,passes,sharp};
}
console.log(run());
```
