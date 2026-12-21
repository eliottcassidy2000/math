# The Moore double star is a circuit after projection

Let (G) be a diameter-two Moore graph of degree (k=r^2+r+1), (r\ge1), with adjacency (A). Write (s=r+1); the nontrivial eigenvalues are (r,-s). The relations for the far endpoint are (Q(e_a-e_b)) with (Q=A+sI). For adjacent (a,b) these have positive coefficient mass (k+r-1), by [the endpoint calculation](https://github.com/eliottcassidy2000/math/blob/3dbc861da7c8d5d3c8e7c012d53e2885ac42c03e/research/moore-dynkin-endpoint-affine-relations-63-64.md).

**Theorem.** For every nonadjacent pair (u,v), the (2k) edges incident to either endpoint form a circuit after applying (Q) to their incidence columns: rank (2k-1), with a unique dependence using every edge. Orient the columns as (e_u-e_a) and (e_v-e_b), for their respective neighbors (a,b). If (w) is their unique common neighbor, the signed dependence has coefficients (+1) at the ordinary spokes of (u) and (-1) at the ordinary spokes of (v), and coefficients (-r^2,+r^2) at (uw,vw). This works at degrees 3, 7, and (conditionally) 57, giving circuit sizes 6, 14, 114.

## Proof

Let (S=N[u]\cup N[v]), of size (2k+1). The spokes alone are a tree. The graph induced on (S) is a theta graph with one length-two path through (w) and (k-1) internally disjoint length-three paths. Indeed, the two sets of private leaves are separately independent. Each private leaf of (u) is at distance two from (v), and its unique intermediate vertex is a private leaf of (v). This gives a matching between the two sets. There are no other edges by girth five.

The tree incidence basis maps onto all sum-zero vectors supported on (S). Its projected rank drop is the dimension of the (-s) eigenspace supported on (S). Since (Q\succeq0), the latter is exactly the nullity of (A_S+sI): a null vector for the principal matrix, extended by zero, has zero (Q)-energy and hence lies in Q's kernel.

Solve this small eigenvector system. If the values at the centers are (x,y), the middle value is (-(x+y)/s). At each private pair the values are ((-sx+y)/(s^2-1)) and ((x-sy)/(s^2-1)). Substituting in either center equation and using (k-1=s(s-1)) gives ((s^2-s-1)(x+y)=0). In particular (y=-x), giving nullity exactly one.

The coefficient vector in the theorem yields the sum-zero vertex vector ((rI-A)(e_u-e_v)). One can check this at each leaf and at each center: the net weight at (u) is ((k-1)-r^2=r). The vector lies in the (-s) eigenspace by the Moore relation (A^2+A=(k-1)I+J). All coefficients are nonzero, so the projected dependence is a circuit.

## What it buys at depth two, and at depth six

Reverse the negatively weighted spokes and apply the [common-displacement construction](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md). The squared-distance equations are summed with the absolute dependence coefficients; these weights are not dyadic shares. The shared mixed term vanishes and positivity forces every relation in the circuit. The mass is 3 at degree 3 and 63 at degree 57, giving depths 2 and 6 respectively.

* For Petersen the circuit already spans the whole rank-five far endpoint kernel: **six positive ties at depth two**, meeting the tie-count lower bound. The edges are a seven-vertex tree, not a six-cycle. As an explicit Kneser labeling take (u=01,v=02,w=34); use the two stars with leaves (23,24,34) and (13,14,34). Their six coefficient magnitudes are all 1. An exact enumeration of the 5,005 six-edge subsets gives 60 projected circuits: 50 on seven vertices (the double stars) and 10 on nine vertices.
* At degree 57 this certifies 113 of the 1729 directions with 114 cheap ties. It does not show how to glue the circuits without paying extra ties. At the optimum, a more general *tree* candidate on 1731 vertices would work if exactly one (-8) eigenvector is supported there and its sum on either side of every tree edge is nonzero. These cut sums are exactly its unique flow coefficients. This is an alternative to searching for an edge cycle on 1730 vertices, not a proof either search succeeds.

The underlying distinction is the [rooted size-change register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): the two marked centers and the matching of private leaves carry the relation, not the edge count or the unmarked cycle type.

## Exact finite replay

```js
const V=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push(''+i+j);
const A=V.map(u=>V.map(v=>+![...u].some(i=>v.includes(i))));
const E=[]; for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(A[i][j])E.push([i,j]);
const cols=E.map(([i,j])=>V.map((_,k)=>BigInt(A[k][i]-A[k][j]+2*((k===i)-(k===j)))));
function rank(M){M=M.map(r=>[...r]);let k=0;
 for(let j=0;j<(M[0]?.length??0);j++){let i=M.findIndex((r,t)=>t>=k&&r[j]!==0n);if(i<0)continue;
 [M[k],M[i]]=[M[i],M[k]];
 for(i=k+1;i<M.length;i++)if(M[i][j]){const a=M[k][j],b=M[i][j];M[i]=M[i].map((v,u)=>a*v-b*M[k][u]);}k++;}
 return k;}
function comb(n,k,i=0,s=[]){if(!k)return [s];let out=[];for(let j=i;j<=n-k;j++)out.push(...comb(n,k-1,j+1,[...s,j]));return out;}
const hist={};let ex=null;
for(const S of comb(15,6))if(S.every((_,j)=>rank(V.map((_,i)=>S.filter((_,k)=>k!==j).map(k=>cols[k][i])))===5)){
 const verts=new Set(S.flatMap(k=>E[k])).size;hist[verts]=(hist[verts]??0)+1;ex??=S.map(k=>E[k].map(i=>V[i]));}
if(JSON.stringify(hist)!=='{"7":50,"9":10}') throw Error(JSON.stringify(hist));
console.log(hist,ex);
```
