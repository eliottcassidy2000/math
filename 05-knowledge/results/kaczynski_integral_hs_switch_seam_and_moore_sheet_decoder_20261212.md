# The integral half-switch seam and the missing Moore sheets

The marked Hoffman–Singleton transport has denominator **15** on its saturated visible lattices, although its ambient rational array has denominator 75. The obstruction in either direction is \((\mathbb Z/3)^{48}\oplus\mathbb Z/5\). Separately, the conditional seven-sheet Moore construction admits a contraction criterion and an exact projector decoder.

## The common mark is in the dual of the sum of row lattices

Let \(N_a,N_b\) be the two half-state versus physical-edge incidence matrices from the [350-state replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) and [physical-edge reconstruction](https://github.com/eliottcassidy2000/math/commit/a181f6b95f1d9a7be99e6115c7be2a2e50a05f55). Write \(L_i\) for the integral row lattice of \(N_i\) in their common 147-dimensional rational row space. Evaluation \(z\mapsto N_i z\) identifies \(L_i^\vee\) with the saturated visible lattice in chart \(i\). Euler's \(Q\) sends \(N_bz\) to \(N_az\) and its transpose reverses this, so marks that remain integral in both charts are exactly \((L_a+L_b)^\vee\). The obstruction in direction \(i\) is the finite character dual of \((L_a+L_b)/L_i\), by reduction of evaluation modulo \(\mathbb Z\) and Smith form of the full-rank inclusion.

The weights \(12/75,7/75,-3/75\) show that the obstruction is killed by 75. Exact modular elimination produces the following local Smith counts, reading depths 0, 1, 2 of the nonzero factors:

| prime | stack | either half |
|---|---|---|
| 3 | 126,21,0 | 98,29,20 |
| 5 | 147,0,0 | 146,1,0 |

There are already 147 factors in each case. The index exponent at 3 is \(29+2\cdot20-21=48\), and the factors are killed by 3. The index exponent at 5 is one, so the second base-five digit of the ambient operator disappears upon restriction. A common mark passes 48 independent ternary tests and one quinary test.

This is a comparison mediated by a retained physical-edge mark. It does not remove the [negative band-5 return](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) of three independently normalized adjacency arrows. Euler's triangle Gram explanation makes the distinction concrete: its negative return is visible in actual triangle sums; the second base-five digit concerns extension off the visible space.

## Conditional degree-57 completion via contraction

Fix an edge in a putative degree-57 Moore graph. Its \(56\times56\) edge grid has 3136 sites, adjacency \(A\) of degree 55 and \(A+8I\succeq0\) by compression. If \(S\) induces a 1-regular graph, positivity on its centered indicator gives \(|S|\le3136(1+8)/(55+8)=448\); at equality \((A+8I)1_S=9\mathbf1\). Such a sheet has eight sites per row and column: restore the root edge and apply the same equality argument to its 450 marked endpoints in the full Moore graph. Each wing sees nine endpoints, one of them its root.

With \(7-k\) sheets fixed, the residual graph \(R\) has \(448k\) sites and degree \(9k-8\). A completion exists **iff** there is a perfect matching \(F\) of \(R\) whose contraction is at most \(k\)-colorable. The forward direction contracts the new sheet edges. Conversely, lifting the color classes gives induced matchings in the grid; the bound of 448 makes every class an equality case. The contraction is simple and \(18(k-1)\)-regular: parallel edges would make a triangle or square in the grid. For \(k=2\) this is a matching with bipartite contraction, equivalently a vector \(x\in\{\pm1\}^{896}\) with \(A_Rx=-8x\). Positivity implies the zero extension is a full-grid kernel vector of \(A+8I\), with no extra linear compatibility check.

If \(\dim\ker(A_R+8I)=k-1\), let \(P\) project orthogonally onto that kernel. Completion is equivalent to constant diagonal \((k-1)/|R|\) with all entries either \((k-1)/|R|\) or \(-1/|R|\). A partition supplies the projector onto its centered indicators. Conversely, the larger value says the corresponding projector rows coincide by \(P^2=P\) and equality of norms. As \(P\mathbf1=0\), every class of equal rows has size \(|R|/k\); its centered indicator lies in the kernel, and hence its induced degree is one. In this minimum-nullity case the completion is unique as an unordered partition. This does not assert that the graph or partition exists.

## Exact finite replay

Take the linked 350-state replay through definition of R, then append:

```js

const color=Array(n).fill(-1),queue=[0];color[0]=0;
for(const i of queue)for(let j=0;j<n;j++)if(R[i][j]===1){
 if(color[j]<0){color[j]=1-color[i];queue.push(j)}
 else if(color[j]===color[i])throw Error("not bipartite")
}
const N=S.map(row=>E.map((_,j)=>+row.includes(j)));
const rows=[0,1].map(s=>color.flatMap((t,i)=>s===t?[i]:[]));
const [Na,Nb]=rows.map(T=>T.map(i=>N[i]));
if(Na.length!==175||Nb.length!==175)throw Error("cut");
const Q=rows[0].map(i=>rows[1].map(j=>R[i][j]===1?12:R[i][j]===6?7:-3));
for(let i=0;i<175;i++)for(let e=0;e<175;e++){
 let a=0,b=0;for(let j=0;j<175;j++){
  a+=Q[i][j]*Nb[j][e]; b+=Q[j][i]*Na[j][e];
 }
 if(a!==75*Na[i][e]||b!==75*Nb[i][e])throw Error("transport");
}
function valuations(T,p,e){
 let M=T.map(r=>r.slice()), m=p**e, out=[];
 for(let j=0;j<e;j++,m/=p){
 let k=0;
 while(k<Math.min(M.length,M[0].length)){
 let u=-1,v; for(let i=k;i<M.length&&u<0;i++)for(let l=k;l<M[0].length;l++)if(M[i][l]%p){u=i;v=l;break}
 if(u<0)break;
 [M[k],M[u]]=[M[u],M[k]];for(const r of M)[r[k],r[v]]=[r[v],r[k]];
 let l=1;while(M[k][k]*l%m!==1)l++;for(let i=k+1;i<M.length;i++){const c=M[i][k]*l%m;if(c)for(let t=k;t<M[0].length;t++)M[i][t]=((M[i][t]-c*M[k][t])%m+m)%m;}
 k++;
 }
 out.push(k); if(k===M.length||k===M[0].length)break;M=M.slice(k).map(r=>r.slice(k).map(x=>{if(x%p)throw Error("not divisible");return x/p}));
 }
 return out;
}
const data=[[N,Na,Nb].map(M=>valuations(M,3,4)),[N,Na,Nb].map(M=>valuations(M,5,3))];
if(JSON.stringify(data)!=="[[[126,21,0,0],[98,29,20,0],[98,29,20,0]],[[147,0,0],[146,1,0],[146,1,0]]]")throw Error(JSON.stringify(data));

```
