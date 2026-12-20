# A fixed contingency table preserves the independent repair-count law

The [forbidden rectangle](https://github.com/eliottcassidy2000/math/blob/91923323d5ec647e96156abae5f5f8f7f9b546fb/research/cauchy-gilbreath-forbidden-rectangle-fence-tree-law.md) is one case of a broader rule. Partition the prime labels into row types and the slots into column types. Fix *any* integer contingency table M=(m_ij) of assigned counts. The chart consists of exactly the permutations realizing M; edges are transpositions preserving it. In particular this gives a repair law for each fixed-table component of an arbitrary block-constant permission board, without assuming its different tables can be glued independently.

Color a move X if it swaps distinct row types within one column type, Y if it swaps distinct column types within one row type, and Z if it swaps two assignments within one cell. Then the three Laplacians commute, and the uniform tree counts of X,Y,Z are sums of independent categorical draws.

**Proof.** On unrestricted permutations, take the right cross-row transposition sum U and the left cross-column transposition sum V. They commute, and the forbidden transitions from the fixed table are exactly the same entries of each: both row and column types change. Symmetry gives equality of the reverse blocks. Thus the two discarded products cancel after compression, leaving X,Y commuting. Within-row swaps preserve the table and commute with U by row-type conjugation; their sum restricts to Y+Z. The left-handed argument completes pairwise commutation. Each color has constant degree, namely
```
deg X = ∑_j ∑_(i<k) m_ij m_kj,
deg Y = ∑_i ∑_(j<l) m_ij m_il,
deg Z = ∑_(i,j) binom(m_ij,2).
```
The graph is connected: within-row swaps set the desired allocation of individual rows into column types; within-column swaps then set which actual column each allocated row receives. Simultaneous diagonalization and weighted Kirchhoff now give the categorical factors. This generalizes the [one-cell common leakage argument](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md).

## Exact support and unmarked maximum

Let r_i,c_j be marginals. Put V=∏m_ij!, A=(∏r_i!)/V, B=(∏c_j!)/V, and N=ABV. A row or column type is pure if it has just one occupied cell. A cell is isolated if both of its types are pure. Define
```
P_c = ∏_(pure column j) c_j!;  P_r = ∏_(pure row i) r_i!;
I = ∏_(isolated cell i,j) m_ij! .
```
The exact support is all integer triples satisfying
```
X+Y+Z=N−1;
B−1 ≤ X ≤ N−A P_c;
A−1 ≤ Y ≤ N−B P_r;
I−1 ≤ Z ≤ N−AB.
```

For X alone, freeze the allocation of actual rows into column types. In a mixed column type, the permitted transpositions on its rows form a connected complete multipartite graph, so they generate every assignment inside that type. A pure type has no X move, so its full bijection stays fixed. Thus there are A P_c components, and B P_r for Y. X+Z fixes the row allocation only and has A components, while Y+Z has B. Z alone fixes both allocations and has AB components. Finally X+Y allows a Z swap in any non-isolated occupied cell: if its column is mixed, use an auxiliary row in that column of a different row type, realizing the swap as three X swaps, and if its row is mixed use Y symmetrically. An isolated cell's bijection cannot move under either color. Fixing all these isolated bijections gives connected subcharts by the earlier allocation argument, so X+Y has exactly I components. The [Hall spectral-slot criterion](https://github.com/eliottcassidy2000/math/blob/0f239acc68893e9aad05377ab2ffe8ea0abba56e/research/riemann-forbidden-cell-fence-exact-joint-support.md) converts these six component counts into the stated necessary and sufficient inequalities.

Freezing both allocations gives AB cells of size V, and changes the quotient from Johnson graphs into their multipartition analogs. For each row type there is a graph of partitions of its named rows into bins of sizes m_ij, with exchanges between bins as edges; similarly for every column type. The quotient is the Cartesian product of these graphs, with exactly V parallel lifts per quotient edge. Each internal cell is the Cartesian product of the full permutation charts on its occupied blocks. Thus the maximum Z count N−AB is achieved precisely by an internal tree in each cell and a tree of the quotient with named lifts. Compare [the full permutation shore lift law](https://github.com/eliottcassidy2000/math/blob/440cf77bdb03d41e5a4ac05999935fdbef3f7349/research/erdos-gilbreath-permutation-shore-named-lift-law.md).

Example: with table ((2,0,0),(0,1,1),(0,1,1)) there are 32 states and the isolated two-slot cell forces exactly 1 to 16 unmarked moves as the sharp Z range. The zero-unmarked endpoint of the single-rectangle theorem is therefore not universal.

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
function check(M){
 const s=M.map(x=>x.reduce((a,b)=>a+b,0)),t=M[0].map((_,j)=>M.reduce((a,x)=>a+x[j],0));
 const R=s.flatMap((x,i)=>Array(x).fill(i)),C=t.flatMap((x,j)=>Array(x).fill(j)),n=R.length;
 const key=M.flat().join(),Q=perm([...Array(n).keys()]).filter(p=>{let v=M.map(x=>x.map(()=>0));p.forEach((j,i)=>v[R[i]][C[j]]++);return v.flat().join()===key}),id=new Map(Q.map((p,i)=>[p.join(),i]));
 const G=Q.map(p=>{
  const L=[[],[],[]];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let q=p.slice();[q[i],q[j]]=[q[j],q[i]];const z=id.get(q.join());
   if(z!==undefined)L[R[i]!==R[j]?0:C[p[i]]!==C[p[j]]?1:2].push(z);
  }return L;
 });
 const fact=x=>x<=1?1:x*fact(x-1);
 const prod=a=>a.reduce((x,y)=>x*y,1),V=prod(M.flat().map(fact)),A=prod(s.map(fact))/V,B=prod(t.map(fact))/V;
 const ii=M.map(x=>x.filter(Boolean).length),jj=t.map((_,j)=>M.map(x=>x[j]).filter(Boolean).length);
 const ranks=[0,A*prod(t.map((v,j)=>jj[j]===1?fact(v):1)),B*prod(s.map((v,i)=>ii[i]===1?fact(v):1)),
 prod(M.flatMap((x,i)=>x.map((v,j)=>ii[i]===1&&jj[j]===1?fact(v):1))),A*B,A,B,1];
 if(Q.length!==A*B*V)throw Error("vertex count");
 for(let h=1;h<=7;h++){
  let seen=new Set(),cnt=0;for(let x=0;x<Q.length;x++)if(!seen.has(x)){
   let q=[x];seen.add(x);cnt++;
   for(const u of q)for(let i=0;i<3;i++)if(h&(1<<i))for(const y of G[u][i])if(!seen.has(y)){q.push(y);seen.add(y);}
  }if(cnt!==ranks[h])throw Error([M,h,cnt,ranks[h]]);
 }
 for(let x=0;x<Q.length;x++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  const p=G[x][i].flatMap(y=>G[y][j]).sort((a,b)=>a-b),q=G[x][j].flatMap(y=>G[y][i]).sort((a,b)=>a-b);
  if(p.join()!==q.join())throw Error([M,x,i,j]);
 }
 return {M,N:Q.length,A,B,V,ranks};
}
for(const M of [[[1,1],[1,1]],[[0,2],[2,1]],[[2,0,0],[0,1,1],[0,1,1]],[[1,0,1],[1,2,1]],[[2,1],[2,2]]])check(M);

```

This is an abstract named-constraint repair model, not a claim about a newly observed prime run.
