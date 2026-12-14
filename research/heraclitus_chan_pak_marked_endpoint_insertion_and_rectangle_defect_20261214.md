# Marked endpoint insertion sees a rectangle that all marginals miss

[The start-count insertion gate](https://github.com/eliottcassidy2000/math/blob/fff30b64a7bf15b8513962a8527937876c8ba9f6/research/ramanujan_chan_pak_weighted_outneighbor_gate_modular_false_boards.md) prices the destination of a path reinserted at its last in-neighbor. Retaining the **other endpoint** gives a stronger fixed-orientation test. There are nonnegative integer endpoint matrices that preserve the exact row and column counts, preserve every closing-edge entry, preserve the support, and agree with a genuine matrix modulo any prescribed positive M, yet fail the new test. Thus even decorating the binary matrix/tournament atlas with all exact endpoint marginals does not make congruence reconstruction physical.

## The marked column gate

Write A[v,w] for the number of Hamilton paths starting at v and ending at w. For an arc v→w, if v has at least one in-neighbor, then
```
A[v,w] <= sum_(v→u, u≠w) A[u,w].
```
In a v-to-w path, remove v and reinsert it immediately after its last in-neighbor. Its next vertex, if any, is an out-neighbor. Because w is an out-neighbor, this move does not touch w or make v last. The new first vertex u is the old second vertex (an out-neighbor distinct from w), and moving v to the front recovers the initial path. This is a fully marked injective map within one column of A. Reversing orientations gives the dual gate within one row. Neither claim is made for a source or sink lacking the required neighbor.

For contrast, when w→v, A[v,w] counts directed Hamilton cycles with marked closing edge w→v. These entries separately carry cycle-flow conservation. Our false matrices below even preserve them individually.

## A four-cell rectangle at any precision

Use vertices 0,...,n−1 with all arcs increasing except n−1→0. Every Hamilton path is either the increasing path or an increasing block ending at n−1 followed by an increasing block starting at 0. The subset of interior vertices in the first block specifies the second kind bijectively. For 1≤v<w≤n−2, fixing v as first and w as last leaves precisely the interior vertices strictly between them free, so A[v,w]=2^(w−v−1). The only starts larger than w at such an endpoint w are w+1, with count one (this includes start n−1 when w=n−2). Hence the marked column inequality is an **equality** for all these interior forward pairs.

Choose k=ceil(log₂ M) and n=k+6. Form a rectangle with rows 1,2 and columns k+3,k+4. Add M at (2,k+3) and (1,k+4), subtract M at (1,k+3) and (2,k+4). The two subtracted entries were 2^(k+1), so none goes to zero; no other support changes. The four cells are all forward, hence no closing-edge entry changes. The rectangle has zero row and column totals, preserving all start and end counts exactly. Each entry is unchanged modulo M, so in particular any prescribed collection of finite linear congruences can be preserved by choosing M to be their common multiple.

At (2,k+3) the left side of a previously tight column gate increases by M. The only other change in its column is in row 1, which is not an out-neighbor of 2, so the right side is unchanged. This false matrix therefore cannot be the endpoint matrix of the **retained marked tournament**. It has not been excluded from every other orientation with the same underlying labels. This is not a scalar Chan–Pak obstruction.

The rectangle is the familiar exchange that leaves a row/column sum read unchanged, now with a marked tournament feasibility inequality distinguishing the two sides. The existing [ordinary multiplication versus address matching dictionary](https://github.com/eliottcassidy2000/math/blob/9a2d266f790c13e653857abdc95b8fdf89833cb7/research/heraclitus_rule90_chanpak_frobenius_positive_lift_barrier_20261214.md) separates a linear readout from physical glue. Here the missing mark is the **orientation relative to both endpoints**, not a higher modular precision or a larger raw count. This supplies a local typed comparison test, not a global absolute shtuka or Gilbreath argument.

```js
function exact(n){
  const edge=(i,j)=>i!==j&&((i<j)!==((i===0&&j===n-1)||(j===0&&i===n-1)));
  const D=Array.from({length:n},()=>Array(n).fill(0));
  for(let u=0;u<n;u++){
    const F=new Int32Array(n*(1<<n));F[(1<<u)*n+u]=1;
    for(let S=1;S<(1<<n);S++)for(let v=0;v<n;v++)if(F[S*n+v]){
      for(let w=0;w<n;w++)if(!(S>>w&1)&&edge(v,w))F[(S|(1<<w))*n+w]+=F[S*n+v];
    }
    for(let v=0;v<n;v++)D[u][v]=F[((1<<n)-1)*n+v];
  }
  return {D,edge};
}
for(let k=0;k<=6;k++){
 const n=k+6,{D,edge}=exact(n),i=2,j=k+3;
 const R=(C,v,w)=>C.reduce((a,row,u)=>a+(edge(v,u)&&u!==w?row[w]:0),0);
 for(let v=1;v<n-2;v++)for(let w=v+1;w<n-1;w++)
   if(D[v][w]!==2**(w-v-1)||D[v][w]!==R(D,v,w))throw Error('tight gate');
 for(let m=k?2**(k-1)+1:1;m<=2**k;m++){
  const B=D.map(r=>r.slice());B[i][j]+=m;B[1][j+1]+=m;B[1][j]-=m;B[i][j+1]-=m;
  for(let v=0;v<n;v++){
   let row=0,col=0;
   for(let u=0;u<n;u++){const x=B[v][u]-D[v][u];
    if(x%m||(B[v][u]>0)!==(D[v][u]>0)||(edge(u,v)&&x))throw Error('marks');
    row+=x;col+=B[u][v]-D[u][v];
   }
   if(row||col)throw Error('marginals');
  }
  if(B[i][j]-R(B,i,j)!==m)throw Error('defect');
 }
}
```
