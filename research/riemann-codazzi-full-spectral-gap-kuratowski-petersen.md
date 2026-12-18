# Full Codazzi defect spectra: Petersen and both Kuratowski hosts

The [graph-Codazzi identity](https://github.com/eliottcassidy2000/math/blob/4c6f40fda45615f54d1308a7f93325db2cdf2c7e/research/riemann-codazzi-petersen-kuratowski-energy.md) optimized over tensors with prescribed vertex labels. Now normalize the **whole symmetric tensor** in Frobenius norm and remove scalars. The resulting lowest eigenvalues of D*D (summing squared defects on unordered input pairs) are:
 
| Graph | Full gap | Multiplicity | Diagonal / off-diagonal multiplicities |
|---|---:|---:|---:|
| K5 | (13−sqrt(109))/8 | 14 | 4 / 10 |
| K3,3 | (6−3 sqrt(3))/4 | 10 | 4 / 6 |
| Petersen | (13−sqrt(145))/8 | 5 | 5 / 0 |

Thus on Petersen every softest tensor mode is visible in the diagonal ledger. On the two Kuratowski hosts, the same lowest energy is attained by extra tensor modes that change no diagonal labels at all. These are different questions from the optimized Rayleigh quotients with only the vertex norm fixed.

## Diagonal calculation

Let d be the regular degree, A the adjacency, B the unsigned vertex-edge incidence, and lambda and mu the vertex and edge diagonals. The block matrix of the energy is
```
[ (d/2) I + A/4      −3 B/4 ]
[     −3 B^T/4        3 I/2 ]
```
For each vertex Laplacian eigenvalue l with 2d−l>0, the corresponding two-dimensional block has trace (3d−l+6)/4 and determinant 3l/16: use B B^T=dI+A. If 2d−l=0, the incidence map kills the vertex vector and only the upper-left scalar d/4 remains. Edge modes in ker B have value 3/2. For the three graphs, the vertex data are 0,5 (multiplicities 1,4); 0,3,6 (1,4,1); and 0,2,5 (1,5,4). The smaller nonzero roots give the diagonal entries in the table. The connected scalar zero mode agrees with [Bourzik–Dani–Nabil](https://arxiv.org/html/2612.03660v1) because the graph Lie algebra is nilpotent.

## Off-diagonal characters and exact check

A signed vertex flip acts on x_i by its independent sign, and on z_ij by the product of its endpoint signs. The homogeneous symmetric tensor with entries ab and ba therefore belongs to the XOR character of those two basis masks. Distinct characters have orthogonal output, so the full operator splits into tiny matrices. With integer symmetric off-diagonal basis tensors of squared norm two, and the Koszul coefficients doubled, the block Gram matrices below have to be divided by eight. In K5 ten blocks have polynomial (t−12)²(t²−26t+60); in K3,3 six have (t−12)²(t²−24t+36). Each smallest root matches that graph’s diagonal minimum. In Petersen all off-diagonal raw eigenvalues are at least six, so they cannot compete with the small diagonal root.

This replay certifies the complete off-diagonal block polynomial table. Each tested polynomial has degree at most four; evaluating at 0 through 4 proves equality over the integers. No numerical eigenvalue tolerance is used.

```js
const edges=(n,test)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat().filter(([i,j])=>test(i,j));
const complete=edges(5,()=>true), bip=edges(6,(i,j)=>i<3&&j>=3);
const P=[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[5+i,5+(i+2)%5]),...Array.from({length:5},(_,i)=>[i,5+i])];
function gcalc(n,E){
 const N=n+E.length, L=Array.from({length:N},()=>Array.from({length:N},()=>new Int8Array(N)));
 E.forEach(([i,j],r)=>{const z=n+r;
  L[i][j][z]=1;L[j][i][z]=-1; L[i][z][j]=L[z][i][j]=-1;L[j][z][i]=L[z][j][i]=1;});
 const cb=Array.from({length:n},(_,i)=>1<<i).concat(E.map(([i,j])=>(1<<i)|(1<<j))), B=new Map;
 for(let a=0;a<N;a++)for(let b=a;b<N;b++){
  const h=cb[a]^cb[b],v=new Map(),f=i=>i===a?b:i===b?a:-1;
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=0;k<N;k++){
   const x=(f(j)<0?0:L[i][f(j)][k])-(f(i)<0?0:L[j][f(i)][k])-(f(k)<0?0:L[i][j][f(k)]-L[j][i][f(k)]);
   if(x)v.set((N*i+j)*N+k,x);
  }
  if(!B.has(h))B.set(h,[]);B.get(h).push([a,b,v]);
 }
 const out=[];
 for(const [h,V] of B){
  const G=V.map(([a,b,m])=>V.map(([c,d,l])=>{let t=0;for(const [k,x] of m)t+=x*(l.get(k)??0);return t;}));
  out.push([h,G,V.map(x=>x.slice(0,2))]);}
 return out;
}
const tests=[
 [[5,complete],[[10,[12,12],[26,60]],[5,[16,16,16,16]],[10,[10,16,16]],[5,[12,12,12]]]],
 [[6,bip],[[6,[12,12],[24,36]],[9,[10]],[6,[14,14,14]],[18,[10,14]],[9,[12,12]]]],
 [[10,P],[[15,[10]],[30,[6,18]],[10,[14,14,14]],[30,[10,14]],[135,[12]]]]
];
function det(A){if(!A.length)return 1;return A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);}
let checks=0;
for(const [[n,E],types] of tests){
 const counts=types.map(()=>0);
 for(const [h,G] of gcalc(n,E).slice(1)){
  const values=Array.from({length:5},(_,x)=>det(G.map((r,i)=>r.map((v,j)=>(i===j?x:0)-v))));
  const i=types.findIndex(([num,roots,q])=>roots.length+(q?2:0)===G.length&&values.every((y,x)=>y===roots.reduce((Y,a)=>Y*(x-a),q?x*x-q[0]*x+q[1]:1)));
  if(i<0)throw Error([n,h,G]); counts[i]++;checks++;
 }
 if(counts.some((v,i)=>v!==types[i][0]))throw Error([n,counts]);
}
if(checks!==298)throw Error("coverage");
```

The scope is the standard graph Lie algebra on each named graph. After suppression the appropriate K3,3 chart instead has weighted edges, as in the [physical path calculation](https://github.com/eliottcassidy2000/math/blob/4c6f40fda45615f54d1308a7f93325db2cdf2c7e/research/riemann-codazzi-petersen-kuratowski-energy.md); the unweighted full-tensor gap in this note is not being substituted for that weighted path problem. The result concerns the local-to-parallel energy, not which tetrahedral sums exist.
