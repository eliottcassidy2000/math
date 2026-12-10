# Moore exterior matchings cannot preserve a coarser column grid

**Theorem.** At any marked edge of a diameter-two Moore graph of degree \(57\), if such a graph exists, its canonical exterior row matchings generate a primitive, nonsolvable permutation group on the \(56\) column labels. In fact every complex invariant subspace of the mean-zero column representation has dimension divisible by \(5\). The same divisibility at degree \(7\) forces a doubly transitive matching group; direct replay gives \(S_6\) at each of the 175 Hoffman–Singleton edges. This rules out common block or translation models for the exterior matching bank, not the Boolean fixture or existence of a Moore graph.

The input is the exterior grid around a *marked edge*, as opposed to the tree around a single root in the [classical Moore argument](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). The recent [56-star rational certificate](https://github.com/eliottcassidy2000/math/commit/d2b85335d855199d16e519997e1ef98eedfa51ac) concerns fractional load constraints. Those constraints alone do not produce the permutations used here.

The parallel [equitable-quotient proof](https://github.com/eliottcassidy2000/math/commit/c04136e037381913200ccbb924ac1e8956d7df13) obtains the common-partition obstruction from the full Moore adjacency. The exterior trace below also treats arbitrary invariant subrepresentations, identifies the degree-seven permutation group by exact replay, and tests row-dependent partition gauges.

## 1. The exterior permutation partition

At an edge \(uv\), write \(n=d-1\), and index the other neighbors of \(u\) and of \(v\) as row and column labels. The \(n^2\) remaining vertices form an \(n\times n\) grid: an exterior vertex has a unique neighbor in each shell, and a row label and a column label have exactly one common neighbor. These are exterior since triangles and four-cycles are forbidden. Exterior edges stay out of each row and each column (they would make a triangle with the corresponding shell neighbor). Between distinct rows \(i,j\) the edges form a perfect matching: any exterior vertex in row \(i\) has a unique two-step route to the shell anchor of row \(j\), through the desired exterior vertex. Write the permutation matrix of that matching as \(P_{ij}\), using the **same canonical column labels** on every row, and set \(P_{ii}=0\), \(P_{ji}=P_{ij}^{\mathsf T}\).

Between exterior vertices in different rows and different columns there is exactly one direct or two-step route, all within the exterior rather than through a shell. For the same column they already have a common shell neighbor. Thus for all \(i\ne j\)
\[
       P_{ij}+\sum_{k\ne i,j}P_{ik}P_{kj}=J_n-I_n .       \tag{1}
\]
Together with the identity permutation, the permutations on the left of (1) send any given column to all \(n\) columns once. In particular \(G=\langle P_{ij}:i\ne j\rangle\) is transitive.

## 2. A trace divisibility test on every invariant subspace

Let \(W\subset\mathbf1^\perp\subset\mathbb C^n\) be \(G\)-invariant, with dimension \(w\). Let \(L\) be the exterior adjacency restricted to \(W^n\), written in row blocks \(P_{ij}|_W\). It is Hermitian, has trace zero (zero diagonal blocks), and
\[
               L^2+L=n I-J_n\otimes I_W ,
\]
where \(J_n\) acts in the row index: diagonal blocks equal \((n-1)I_W\), and (1) gives every off-diagonal block equal to \(-I_W\). Also \(\sum_{j\ne i}P_{ij}=J_n-I_n\): each row vertex has \(n-1\) neighbors with distinct column labels (two neighbors of the same column would produce a four-cycle through that column's shell anchor). Therefore the constant-in-row subspace of \(W^n\) has eigenvalue \(-1\), with dimension \(w\).

On its orthogonal complement, dimension \((n-1)w\), the eigenvalues \(r>s\) are the two roots of \(z^2+z=n\). If \(M_+\) denotes the multiplicity of \(r\) there, trace zero gives
\[
       (r-s)M_+=[1-s(n-1)]w .                          \tag{2}
\]
For \(n=56\) the scalar is \(M_+=147w/5\) (roots \(7,-8\)); for \(n=6\) it is \(M_+=16w/5\) (roots \(2,-3\)). Either forces \(5\mid w\). For \(n=6\) the whole mean-zero representation has dimension \(5\), so it is irreducible. The commutant of a permutation representation has dimension equal to the number of orbits on ordered pairs (its entries are constant on those orbits). The trivial and mean-zero summands imply precisely two orbits, i.e. double transitivity.

At \(n=56\), a nontrivial \(G\)-invariant partition with \(q\) blocks gives a \(q-1\) dimensional mean-zero space of block-constant functions. Transitivity implies equally sized blocks, so \(q\mid56\), and (2) requires \(q\equiv1\pmod5\). None of \(2,4,7,8,14,28\) qualifies. This proves primitivity. Solvable faithful primitive groups have prime-power degree: a minimal nontrivial normal subgroup of a solvable group is elementary abelian; primitivity forces its orbits to form a single orbit; an abelian faithful transitive subgroup is regular, as a point stabilizer fixes all points. Since \(56\) is not a prime power, \(G\) is nonsolvable.

Even allowing **different** column partitions in different rows cannot evade the obstruction. If each matching carries the partition in one row to that in the next, the corresponding spaces of block-constant functions are carried isomorphically by all direct and composed matchings. Applying (1) to one of these spaces gives inclusion in the other under \(J_n-I_n\). Since \(J_n\) already maps into every such space, the identity does too. The spaces have the same dimension and hence coincide in the original canonical column labels. Thus the spectra above also exclude row-dependent reindexings designed to exhibit common blocks. In particular there is no regular translation model hidden by independent row gauges.

## 3. Exact smaller controls and geometric scope

At degree two the planar pentagon \(C_5\) has an exterior of one point for each marked edge. At degree three use Petersen's ten duads of five labels, equivalent to the [antipodal dodecahedral realization](https://github.com/eliottcassidy2000/math/commit/5a5688901b59ea1744bd3f92e1c5637da07ed480). The exterior has become a square grid of four points, with the only inter-row matching the column transposition, of order two. It is a square grid of labels at a marked edge, not a planar embedding of Petersen. This cleanly separates the planar C5 starting point from the cubic dodecahedral quotient. The ordinary triangular, hexagonal and square lattices in the [angular footprint comparison](riemann_borsuk_sharp_angular_petersen_footprint_20261210.md) describe local root directions, not more block models for the matching bank.

The following exact replay checks (1) and enumerates the groups at every edge of the three existing graphs, with the usual five pentagon/five pentagram model of Hoffman–Singleton. Its output is the order histogram by marked undirected edge: \(\{1:5\},\{2:15\},\{720:175\}\). In particular every degree-seven matching group is the full \(S_6\). The proof of the conditional degree-57 obstruction does not require this enumeration, any search of the 56-star fixture, or a classification of primitive groups of degree 56.

```js
console.log((() => {
const mod=(x,p)=>((x%p)+p)%p;
const cycles=()=>Array.from({length:5},(_,i)=>[(i+1)%5,(i+4)%5]);
const ds=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ds.push((1<<i)|(1<<j));
const pet=ds.map(a=>ds.flatMap((b,i)=>(a&b)?[]:[i]));
const hs=Array.from({length:50},()=>[]);
const add=(a,b)=>{hs[a].push(b);hs[b].push(a)};
for(let a=0;a<5;a++) for(let b=0;b<5;b++){
 add(5*a+b,5*a+(b+1)%5);
 add(25+5*a+b,25+5*a+(b+2)%5);
 for(let k=0;k<5;k++) add(5*a+b,25+5*k+mod(a*k+b,5));
}
const run=G=>{
 const histogram={};
 for(let x=0;x<G.length;x++) for(const y of G[x]) if(x<y){
  const R=G[x].filter(z=>z!==y), C=G[y].filter(z=>z!==x), n=R.length;
  const grid=R.map(i=>C.map(j=>{
   const w=G[i].filter(z=>G[j].includes(z));if(w.length!==1)throw Error("grid");
   return w[0];
  }));
  if(new Set(grid.flat()).size!==n*n)throw Error("grid not distinct");
  const P=grid.map((row,i)=>grid.map((other,j)=>i===j?null:row.map(a=>{
   const B=other.flatMap((b,k)=>G[a].includes(b)?[k]:[]);
   if(B.length!==1)throw Error("matching");return B[0];
  })));
  for(let i=0;i<n;i++)for(let a=0;a<n;a++){
   const cols=P[i].filter(Boolean).map(p=>p[a]);
   if(new Set(cols).size!==n-1||cols.includes(a))throw Error("column sum");
  }
  const gen=[];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){
   if(new Set(P[i][j]).size!==n)throw Error("nonpermutation");
   gen.push(P[i][j]);
   for(let a=0;a<n;a++){
    const outputs=[P[i][j][a]];
    for(let k=0;k<n;k++)if(k!==i&&k!==j)outputs.push(P[k][j][P[i][k][a]]);
    if(new Set(outputs).size!==n-1||outputs.includes(a))throw Error("row identity");
   }
  }
  const seen=new Set(), q=[Array.from({length:n},(_,i)=>i)];
  for(let k=0;k<q.length;k++){
   const s=q[k], key=s.join();if(seen.has(key))continue;seen.add(key);
   for(const g of gen){const w=s.map(x=>g[x]);if(!seen.has(w.join()))q.push(w)}
  }
  histogram[seen.size]=(histogram[seen.size]||0)+1;
 }
 return histogram;
};
return [cycles(),pet,hs].map(run);
})());
```
