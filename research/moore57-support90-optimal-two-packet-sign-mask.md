# Sharp coordinate mask and exact fault distance for the outside sign read

Conditional on the 90-site equality layout. The [full outside reconstruction](https://github.com/eliottcassidy2000/math/blob/9d05818647827401791c3627fe52ccf9c95c4129/research/moore57-support90-recover-banks-from-outside-graph.md) detects its sign direction as the line of −3 eigenvectors vanishing on **all** degree-55 vertices. The [one-bank marked trace](https://github.com/eliottcassidy2000/math/blob/416fc74e4e0d1541ec81aa29688c38b174c7a43e/research/moore57-support90-marked-outside-spectrum-separates-signs.md) instead assumes a sign mark and reads the two spectra. Here we price the zero-mask that supplies that sign mark. If there are c support cycles across both signs, exactly **c−2** degree-55 coordinate equations suffice and are necessary in this eigenvector read. No existing cycle labels are needed to select the equations.

On the −3 eigenspace, write an exterior vector as Lᵀx, where x is constant on each support cycle and has total sum zero. Negate the coefficients of x on the negative shore and call the resulting cycle coefficients t. Give cycle i signed mass b_i equal to its length on the positive shore and minus its length on the negative shore. Centering is exactly sum_i b_i t_i=0. A two-packet joining cycles i,j reads t_i−t_j. Every pair of opposite cycles is available, with l_i l_j distinct physical two-packets realizing that edge. A set of selected coordinates thus gives a bipartite multigraph on the support cycles. In the zero kernel t is constant on each connected component. If there are k components, the kernel dimension is k when **every** component has signed mass zero, and k−1 otherwise.

In particular the sign line is isolated exactly if the graph is connected or has two components of nonzero signed mass. It cannot be isolated with fewer than c−2 coordinates by dimension. For attainment, the full coordinate read has rank c−2, so choose an independent row basis of its restriction to the −3 eigenspace. This is computable using H and the degree-55 list alone; any one such basis gives the same sign line. In the named cycle model a spanning tree on all but one cycle also works when the remaining complete bipartite graph has both shores nonempty. If one shore is a single cycle, isolate a cycle on the other shore (the two-cycle case simply uses no coordinates).

## Recovering a class with faulty reports

For an arbitrary rational −3 eigenvector, consider recovery modulo the sign line from its coordinate values, rather than from perfect zero tests. For a bank of selected physical two-packets, let D be the minimum of:
1. the weight of a bipartition cut whose two parts both have signed mass zero;
2. the weight of a three-way cut into nonempty parts, with no restriction on mass.

Weights count selected coordinates, including repetitions of a cycle pair at distinct two-packet vertices; an unavailable cut has cost infinity. This is the exact minimum number of changed reports between distinct classes. Indeed deleting a set of edges leaves an extra kernel vector exactly when at least three components survive or when two balanced components survive. Connected components can be grouped into three parts, and cutting any displayed partition creates the needed kernel: if a balanced split fragments further, there are at least three components. This proves both directions. As a result e wrong values and s marked erasures are uniformly correctable precisely if 2e+s<D, with the trivial one-class interpretation at c=2. This is an exact linear observation model, not an error claim about a perturbed outside adjacency matrix.

## All 2,025 reports

If all coordinate values are read, edges have weight l_i l_j. A balanced split taking total length a from each shore costs 2a(45−a); the possible a are exactly the common positive proper subset sums of the two length lists.

The three-way minimum also has a small exact calculation. Fix one representative cycle in each of its three parts. For fixed negative allocations the retained weight sum_h a_h b_h is linear in the positive allocations, so all remaining positive length may be placed into one part maximizing it. Holding that placement fixed, all remaining negative length may be moved into one maximizer as well. Nonemptiness remains certified by the three representatives. Thus enumerate the three representative cycles and nine joint destinations. Subtract maximum retained weight from 2025.

For instance two lists (5,40) have balanced-cut cost 400 and three-way cost 425, as do two lists of nine 5's. The one-cycle vs. two-cycle lists (45) and (5,40) have no balanced split, and all 2025 reports must be erased to lose their sole nonconstant class. An exhaustive check for 88 pairs of small length lists confirms the reduced three-way calculation. These are statements about the specified lists, not examples known to be realized in Moore-57.

The atlas's [exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) led to three archival transfers: [tagging at the observation layer](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) suggests counting actual coordinate deletions rather than cycle types; [Pascal temporal repair](https://github.com/eliottcassidy2000/math/commit/23be2e19bade5399a0aaef37378010524bacd598) suggests applying the difference operator before pricing errors; and [the mixed quadratic-apex budget](https://github.com/eliottcassidy2000/math/commit/a7bd7223546973abdbd718ac4308ab5942e45678) suggests computing one distance for wrong and missing values. None imports a prime-wall or existence result.

```js
function prices(L,R) {
 const n=L.length+R.length,w=[...L,...R],shore=w.map((_,i)=>+(i>=L.length)),tot=L.reduce((s,x)=>s+x,0);
 let B=Infinity,T=Infinity;
 for(let mask=1;mask<(1<<n)-1;mask++) {
  const z=[0,0];w.forEach((x,i)=>{if(mask>>i&1)z[shore[i]]+=x});
  if(z[0]===z[1]) B=Math.min(B,2*z[0]*(tot-z[0]));
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const roots=[i,j,k],a=[0,0,0],b=[0,0,0];roots.forEach((i,h)=>(shore[i]?b:a)[h]=w[i]);
  for(let u=0;u<3;u++)for(let v=0;v<3;v++){
   let kept=0;
   for(let h=0;h<3;h++)
    kept+=(a[h]+(h===u?tot-a.reduce((s,x)=>s+x,0):0))*(b[h]+(h===v?tot-b.reduce((s,x)=>s+x,0):0));
   T=Math.min(T,tot*tot-kept);
  }
 }
 return [B,T];
}
function* parts(n, m=1, v=[]){if(!n)yield v;for(let x=m;x<=n;x++)yield* parts(n-x,x,[...v,x]);}
let runs=0;
for(let N=1;N<=5;N++)for(const L of parts(N))for(const R of parts(N)){
 const w=[...L,...R],n=w.length;let B=Infinity,T=Infinity;
 for(let mask=0;mask<3**n;mask++){
  const t=mask.toString(3).padStart(n,'0').split('').map(Number),k=new Set(t).size;
  if(k<2)continue;
  const a=[0,0,0],b=[0,0,0];
  w.forEach((wi,i)=>(i<L.length?a:b)[t[i]]+=wi);
  const cut=N*N-a.reduce((s,x,i)=>s+x*b[i],0);
  if(k===3)T=Math.min(T,cut);
  else if(a.every((x,i)=>x===b[i]))B=Math.min(B,cut);
 }
 if(String(prices(L,R))!==String([B,T]))throw Error('wrong '+L+' '+R);
 runs++;
}
console.log({runs,examples:[prices([45],[5,40]),prices([5,40],[5,40]),prices(Array(9).fill(5),Array(9).fill(5))]});
```
