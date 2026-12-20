# A forbidden rectangle still gives independent categorical repair counts

[Riemann's one-forbidden-cell law](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md) extends to a whole forbidden rectangle, with no restriction to one marked row or column. Let R be r marked prime labels and B be b marked slots out of n, with f=n−r−b≥0. Keep precisely the permutations σ for which σ(R) avoids B, with transpositions as edges. Color an allowed swap X if it exchanges rows across the cut R, Y if it exchanges images across the cut B, and Z otherwise. An allowed swap cannot have both colors X and Y. The colored Laplacians commute, and the uniform spanning-tree count vector (X,Y,Z) is a sum of independent categorical draws. This is an abstract repair-chart result, not a claim that a new rectangle occurs in the prime census.

## Why the compression still commutes

On the full permutation space let U be the right sum of cross-R transpositions and V the left sum of cross-B transpositions. They commute. Let P project to allowed permutations. An edge from an allowed permutation to a removed one necessarily takes a row of R to a slot of B: it is conjugate both to a right cross-R swap and to a left cross-B swap. Conversely these precisely describe the removed moves from either operator. Hence (I−P)UP=(I−P)VP, and symmetry gives equality of the reverse blocks. The two omitted products cancel in the compressed commutator, so X=PUP and Y=PVP commute.

The right sum of within-R and within-complement transpositions commutes with U by conjugation invariance and preserves the allowed subspace. Its compression is Y+Z, proving [X,Z]=0. The left analog proves [Y,Z]=0. All color degrees are constant:
```
deg X = r f,   deg Y = b f,   deg Z = binom(r,2)+binom(b,2)+binom(f,2).
```
For connectivity, put the desired outputs in the rows of R one by one with swaps, which never force a forbidden slot onto R, then permute the remaining rows freely. On the complement of constants choose one common eigenbasis of the three Laplacians. If an eigenvector has eigenvalues (u,v,w), it supplies one categorical draw with probabilities (u,v,w)/(u+v+w), by the weighted matrix-tree theorem. Named edges are not independent.

## The frozen quotient is a product of Johnson graphs

A Z-only component is specified by the allowed column set σ(R) and the unmarked row set σ⁻¹(B). Those two choices are independent. The remaining states in the cell are the three separate bijections of respective sizes r,b,f, so the cell size is V=r!b!f!, and its Z graph is the Cartesian product of three full transposition graphs. There are
```
L = binom(n−b,r) binom(n−r,b)
```
cells. An X swap changes exactly one element of σ(R) and fixes σ⁻¹(B); a Y swap does the reverse. At each vertex, a prescribed replacement in one subset determines exactly one swap. Thus the quotient is J(n−b,r) □ J(n−r,b), with V parallel edges over every quotient edge.

In particular the exact maximum Z count in any tree is L(V−1). Equality chooses one internal tree in every cell and a named lift of a quotient tree. If Q is the simple Johnson product and T is the common Z-cell graph, the number of extremal trees is τ(T)^L · V^(L−1) · τ(Q). This extends [Euler's frozen rook-board cutoff](https://github.com/eliottcassidy2000/math/blob/c7cbeddd207726c8d720c07abd1babc4bd5096d7/research/euler-restricted-permutation-fence-general-unmarked-tree-cap.md) from singleton marked sets. For n=5,r=b=2 there are nine four-vertex cells and the sharp maximum is 27 unmarked moves among the 35 tree edges.

## Exact small replay

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
function graph(n,r,b){
 const Q=perm([...Array(n).keys()]).filter(x=>x.slice(0,r).every(y=>y>=b));
 const ix=new Map(Q.map((x,i)=>[x.join(),i]));
 return Q.map(x=>{
  const out=[[],[],[]];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const y=x.slice();[y[i],y[j]]=[y[j],y[i]];
   const v=ix.get(y.join());if(v===undefined)continue;
   const c=(i<r)!==(j<r)?0:((x[i]<b)!==(x[j]<b)?1:2);
   out[c].push(v);
  }
  return out;
 });
}
function check(n,r,b){
 const f=n-r-b,G=graph(n,r,b),c=[r*f,b*f,(r*(r-1)+b*(b-1)+f*(f-1))/2];
 for(let x=0;x<G.length;x++){
  if(G[x].some((v,i)=>v.length!==c[i]))throw Error("degree");
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
   const a=G[x][i].flatMap(y=>G[y][j]).sort((a,b)=>a-b),d=G[x][j].flatMap(y=>G[y][i]).sort((a,b)=>a-b);
   if(a.join()!==d.join())throw Error([n,r,b,i,j,x]);
  }
 }
 return G.length;
}
for(let n=3;n<=6;n++)for(let r=1;r<n;r++)for(let b=1;b<=n-r;b++)check(n,r,b);
if(check(5,2,2)!==36)throw Error("check");

```

See also [the exact named-prime edit law in the actual permutation charts](https://github.com/eliottcassidy2000/math/blob/4c961f153dec2cdf33994bfa86974b31d34d5fba/research/cauchy-gilbreath-optimal-fence-single-prime-edit-distributions.md). The rectangle proof reveals which independent draws survive enlargement of the forbidden region; it does not establish prime adjacency or Gilbreath's conjecture.

## No holes in the joint support

When f>0, let N=LV. Exactly the integer triples of sum N−1 in these intervals occur:
```
binom(n−b,r)−1 ≤ X ≤ N−b! binom(n−r,b);
binom(n−r,b)−1 ≤ Y ≤ N−r! binom(n−b,r);
0 ≤ Z ≤ N−L.
```
When f=0, X=Y=0 and Z=N−1.

For X alone, fix the ordered placement of the b slots B, and the connected cross-R transposition graph generates every permutation of the other r+f rows. Thus the component count is b! binom(n−r,b), and similarly for Y. With X+Z only the unordered carrier set of B stays fixed, since Z permutes its B-labels, and with Y+Z only the image subset of R stays fixed. X+Y is connected: use X to set all values in R, then Y to set the remaining values. The Z component count is L.

Apply [Riemann's one-cell Hall argument](https://github.com/eliottcassidy2000/math/blob/0f239acc68893e9aad05377ab2ffe8ea0abba56e/research/riemann-forbidden-cell-fence-exact-joint-support.md) to match the requested color slots to distinct positive spectral factors. The number of factors permitting a set of colors is the rank of the combined Laplacian, or N minus its number of components. The component counts just computed give exactly the displayed interval bounds; Hall therefore certifies every integer triple within them.
