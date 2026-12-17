# The 22-time cover: exact weighted recursion and a rank-twelve physical seam

Use the [22 normalized times](https://github.com/eliottcassidy2000/math/blob/1fcb8dd174a0f7cff140d1a7f57163cb355a7369/research/lonely-runner-sixteen-weighted-rational-time-cover.md). For one normalized speed in (0,3/5], the time arrangement has **355 cells and 302 attainable bad-time masks**. If the only completion is one more physical speed, those masks have **12 distinct completion rows**, of rank **12 over every field**, with every nonzero Smith factor 1. If completion masks are unrestricted, all 302 rows are independent over every field. Thus the exact one-speed continuation needs four bits, not nine; it is unsound to reuse that compression with an arbitrary mask context.

The fixed test board alone gives the exact supremum of the relaxed zero-axis shape, approximately **0.4400210676**, using a seven-mask cover and seven additional speeds approaching the individual maximum at 1/14. The replay optimizes the board exactly, visiting 16,894 residual masks. This replaces the dual inequality by an exact computation for that specific board. It is not a claim that the board is optimal among time choices; the 92-prime target does not change.

## Tensor and recursion

The seam is the integer matrix `C(A,B)=[A∪B = T]`. With both sides unrestricted it is the 22-fold tensor power of the integer matrix with rows (0,1) and (1,1). A sharper restricted-left proof takes the column complement of each of the 302 row masks: the resulting square matrix is `[A⊇A′]`, unitriangular by size in the common row/column order. On the physical two-speed cut, the explicit elimination below uses twelve ±1 pivots and leaves zeros. Clearing the upper entries by integer column operations then gives twelve units and nothing else. All masks used on this cut occur on open speed intervals, so equal slots do not require equal speeds.

This is a finite use of the [arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) method of finding an integral minor, not an application of its adelic asymptotic theorem. The [marked seam archive](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) gives the right distinction: a signature and its integral certificate depend on what context is allowed to meet it. The [micro/macro descent atlas](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/micro_macro_descent_atlas_20261205/README.md) supplies the other half: a residual mask can be a faithful recursive state only when substitutions remain legal in the relevant continuation.

Write f(A) for the largest possible normalized product of φ^15 factors of cells attaining mask A, where normalized means divided by the single-speed maximum. One runner contributes f; two blocks compose by max-times contraction over union. Equivalently use the residual recursion

    V(∅)=1,
    V(U)= max over A containing a fixed selected t∈U of f(A) V(U\A).

It has a unique solution: each call deletes the selected named time. This is the explicit descent certificate. Kleene's recursion theorem can supply an index to an implementation that needs to invoke its own checker, but the theorem gives no termination claim. Here termination comes from |U|; for a changing denominator the argument would require a new decreasing mark. The supremum from the mask recurrence is tight for the finite relaxed board: for each maximizing open cell approach its best point from inside, perturb to make all speeds distinct, and fill unused slots near 1/14. None of this shows the resulting speeds block times outside the selected board.

```js
const B=[19,38,51,59,60,62,65,67,69,71,78,124,133,135,155,158,166,169,174,177,179,191].map(BigInt);
const lt=([a,b],[c,d])=>a*d<c*b,eq=(a,b)=>!lt(a,b)&&!lt(b,a),mul=([a,b],[c,d])=>[a*c,b*d];
const F=([a,b])=>[a*b**14n,(a+b)**15n], best=[1n,14n], F0=F(best);
let E=[[0n,1n],[3n,5n]];
for(const k of B)for(let j=0n;16n*j<=2n*k+1n;j++)for(const e of [-1n,1n]){
 const p=[16n*j+e,2n*k];if(lt(E[0],p)&&lt(p,E[1]))E.push(p);
}
E=E.sort((a,b)=>lt(a,b)?-1:lt(b,a)?1:0).filter((x,i,z)=>!i||!eq(x,z[i-1]));
const M=([a,d])=>B.reduce((m,k,i)=>{const r=2n*k*a%(16n*d);return (r<d||r>15n*d)?(m|(1<<i)):m;},0);
const D=new Map();
for(let j=1;j<E.length;j++){
 const [a,b]=[E[j-1],E[j]],s=[a[0]+b[0],a[1]+b[1]],m=M(s),r=lt(best,a)?a:lt(b,best)?b:best;
 const q=F(r),z=[q[0]*F0[1],q[1]*F0[0]];
 if(!D.has(m)||lt(D.get(m).z,z))D.set(m,{m,z});
}
if(E.length!==356||D.size!==302||E.slice(1).some(x=>!D.has(M(x))))throw Error("mask partition");
const A=[...D.keys()],full=(1<<B.length)-1;
let N=A.map(a=>A.map(b=>(a|b)===full?1n:0n));
if(new Set(N.map(r=>r.join(""))).size!==12)throw Error("decision signatures");
let k=0;
for(;k<N.length;k++){
 let p=-1,q=-1;
 for(let i=k;i<N.length&&p<0;i++)for(let j=k;j<N.length;j++)if(N[i][j]===1n||N[i][j]===-1n){p=i;q=j;break;}
 if(p<0)break;
 [N[k],N[p]]=[N[p],N[k]];
 for(let i=0;i<N.length;i++)[N[i][k],N[i][q]]=[N[i][q],N[i][k]];
 for(let i=k+1;i<N.length;i++)if(N[i][k]){
  const a=N[i][k]*N[k][k];for(let j=k+1;j<N.length;j++)N[i][j]-=a*N[k][j];N[i][k]=0n;
 }
}
if(k!==12||N.slice(k).some(r=>r.slice(k).some(x=>x!==0n)))throw Error("integral seam");
let X=[...D.values()].filter(a=>a.m);
X=X.filter(a=>!X.some(b=>a!==b&&(a.m&~b.m)===0&&!lt(b.z,a.z)));
const I=B.map((_,i)=>X.filter(x=>x.m&(1<<i))), order=B.map((_,i)=>i).sort((a,b)=>I[a].length-I[b].length);
const cache=new Map([[0,[[1n,1n],[]]]]);
function solve(m){
 if(cache.has(m))return cache.get(m);
 const i=order.find(i=>m&(1<<i));let p=[0n,1n],v=[];
 for(const z of I[i]){const [q,a]=solve(m&~z.m),q2=mul(q,z.z);if(lt(p,q2)){p=q2;v=[z.m,...a];}}
 const y=[p,v];cache.set(m,y);return y;
}
const [p,v]=solve(full), shape=mul([15n**15n*F0[0]**14n,F0[1]**14n],p);
if(X.length!==111||cache.size!==16894||v.length!==7||
  !lt([44002106n**15n,100000000n**15n],shape)||
  !lt(shape,[44002108n**15n,100000000n**15n]))throw Error("weighted optimum");
```
