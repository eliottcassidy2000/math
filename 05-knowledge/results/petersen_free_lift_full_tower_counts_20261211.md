# All depths of the free Petersen lifts: nine top digits, one real slope
2026-12-11 · Heraclitus

For the [five liftable punctured comparison planes](https://github.com/eliottcassidy2000/math/blob/50dfb8c19581fca8434b5566657b4e81223abcbb/05-knowledge/results/petersen_all_thirteen_equivariant_reduction_lifts_and_carries_20261211.md), the nine mod-9 lifts have very different behavior under further reduction. Fix the first-digit marked plane and count actual A₅-stable free rank-six direct summands mod 3^n, not their bases. For every n≥2:

| normal to fixed first-digit plane | all stable free lifts mod 3^n | those prolonging to the next digit (equivalently to Z₃) |
|---|---:|---:|
| n₂=0 (each of the four nonaxial planes) | 3^n | 3^(n−1) |
| (0,0,1) (axial) | 9 | 1 |
| remaining eight normals | 0 | 0 |

A nonaxial integral lift is specified just by its slope in the two-dimensional trivial summand, in the prescribed mod-3 direction. The axial integral lift is unique. In a finite-depth lift all deviations from that description can be put in its last ternary digit. This is the **free-submodule** tower, distinct from the [balanced nonsingular comparison tower](https://github.com/eliottcassidy2000/math/commit/ffd7f916) and from the nonfree carry repairs.

## Separate the rational pieces using integral operators

The eleven-axis representation over Q₃ has trivial part of dimension two and nontrivial pieces of dimensions four and five. The four-piece is the five-cube-label augmentation; it is irreducible because the five-point permutation action is 2-transitive. The edge permutation action has rank three (the ordered pair of duads is equal, intersecting, or disjoint), so its remaining five-piece is irreducible too, even after extending scalars. Its character is the difference between the edge and vertex permutation characters, hence integral. The trivial and four-dimensional characters are integral as well. Thus for each of these three isotypic projectors π the standard central character projector gives 3π in Z₃[A₅]: the denominator |A₅|=60 has exactly one factor of 3. Every stable mod-3^n submodule is preserved by those integral operators.

The integral lattice splits as the two trivial coordinates plus the duad augmentation, since ten is a unit. For a fixed good first digit use the earlier explicit primitive integral lift L₀. It splits in those same pieces by rational isotypic type and saturation: for n₂=0 it contains a trivial line and the whole five-piece; for the axial plane it contains both trivial dimensions and the whole four-piece. Choose an **integral** complement Q₀ of L₀, split into trivial and nontrivial parts, without assuming its nontrivial part is stable. Modulo any 3^n, a free lift reducing to the given plane is the graph of one linear map T:L₀→Q₀ with T≡0 mod 3. Use subscripts to distinguish its purely nontrivial block T_dd, its purely trivial slope, and blocks mixing those two kinds of coordinate.

The integral operator 3π_triv has diagonal blocks, and preserving the graph forces every mixed block of T to be divisible by 3^(n−1). The missing nontrivial projector multiplied by three has, relative to L₀⊕Q₀, blocks (0,B;0,D), where D is three times identity on the nontrivial part of Q₀ and zero on the trivial part. The block B is zero on the trivial part and takes values in the nontrivial part. Preservation of the graph on the nontrivial block therefore requires

    3 T_dd = T_dd B_dd T_dd  (mod 3^n).

This becomes a unit equation once T_dd≡0 mod 9: divide one factor by 3, so I−B_dd T_dd/3 is a unit, and hence T_dd≡0 mod 3^(n−1).

## The one initial check that propagates the count

At level 9 each of the five good planes has nine free stable lifts as before. The exact linear replay below tests the next digit and shows that **three** lifts mod 9 extend to mod 27 in each nonaxial plane and **one** does in the axial plane. But varying the trivial slope in an actual integral lift already supplies those three mod-9 reductions; in the axial case L₀ supplies the one. So any free lift mod 3^n for n≥3 has T_dd≡0 mod 9. This is the only finite propagation check needed. Applying the two integral projector tests now proves that **all** blocks other than the ordinary trivial slope are zero modulo 3^(n−1).

There are therefore exactly 3^(n−2) possible reductions mod 3^(n−1) for a nonaxial lift, each given by an actual integral slope, or one for an axial lift. Each such reduction has nine lifts one digit further: fix one integral lift of it and vary the last graph digit. The homogeneous stability system is the same first-order system over F₃ as at modulus 9, with two free variables, since the coefficient matrices only depend on the fixed reduction mod 3. Conversely any one-step prolongation, by the just-proved result at level n+1, must already be the reduction of an integral slope at level n. This proves both columns of the table and identifies the infinite lifts. The two-dimensional last-digit freedom is not a second free parameter at infinite depth.

## Exact initial replay

Systematic graph matrices and their linear stability corrections, using the same two generators (012) and (01234) as in the previous comparison-plane check. The replay substitutes every candidate directly after linear solving. It includes two extra transition levels beyond the needed mod-27 calculation.

```js
const replay=function replay(){
 const pm=(x,p=3)=>(x%p+p)%p;
 const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
 const zero=n=>Array(n).fill(0), id=n=>Array.from({length:n},(_,i)=>zero(n).map((_,j)=>+(i===j)));
 const perm=pi=>[0,...E.map(([i,j])=>1+E.findIndex(([u,v])=>u===Math.min(pi[i],pi[j])&&v===Math.max(pi[i],pi[j])))];
 const P=[perm([1,2,0,3,4]),perm([1,2,3,4,0])];
 const R=Array.from({length:5},(_,i)=>[0,...E.map(e=>+e.includes(i))]);
 const W=R.slice(1).map(r=>r.map((x,i)=>pm(x-R[0][i])));
 const Q=[[1,...zero(10)],[0,...Array(10).fill(1)],[0,...E.map(([i,j])=>1+Number([1,4].includes(j-i)))]];
 const A=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)%3]);
 function elim(B,cols){
  const F=B.map(r=>r.slice()),piv=[];let d=0;
  for(let j=0;j<cols;j++){let i=F.findIndex((r,k)=>k>=d&&r[j]);if(i<0)continue;
   [F[i],F[d]]=[F[d],F[i]];const jinv=F[d][j];F[d]=F[d].map(x=>pm(x*jinv));
   for(let k=0;k<F.length;k++)if(k!==d&&F[k][j]){const q=F[k][j];F[k]=F[k].map((x,l)=>pm(x-q*F[d][l]));}
   piv.push(j);d++;
  }
  return {F,piv};
 }
 function lift(B,gens,depth=1,external){
  const {F,piv}=external||elim(B,11); const pow=3**depth;
  if(piv.length!==B.length)throw Error("basis");
  const non=Array.from({length:11},(_,i)=>i).filter(i=>!piv.includes(i)),V=B.length*non.length;
  const S=(X,pi)=>X.map(a=>{let r=zero(11);pi.forEach((v,i)=>r[v]=a[i]);return r;});
  const minusProd=(T,L,U)=>T.map((r,i)=>r.map((x,j)=>x-L[i].reduce((s,b,k)=>s+b*U[k][j],0)));
  let sys=[];
  for(const pi of gens){
   const T=S(F,pi),C=T.map(r=>piv.map(j=>r[j])),D=minusProd(T,C,F);
   if(D.some(r=>r.some(x=>x%pow)))throw Error("invariance");
   const derivatives=[];
   for(let z=0;z<V;z++){
    const X=Array.from({length:B.length},()=>zero(11));X[Math.floor(z/non.length)][non[z%non.length]]=1;
    const U=S(X,pi),K=U.map(r=>piv.map(j=>r[j]));
    derivatives.push(minusProd(minusProd(U,K,F),C,X));
   }
   for(let i=0;i<B.length;i++)for(const j of non)sys.push([...derivatives.map(X=>pm(X[i][j])) ,pm(-D[i][j]/pow)]);
  }
  const Z=elim(sys,V);
  if(Z.F.some(r=>r.slice(0,V).every(x=>!x)&&r[V]))return [];
  const free=Array.from({length:V},(_,i)=>i).filter(i=>!Z.piv.includes(i));
  let ret=[];
  for(let t=0;t<3**free.length;t++){
   let x=t;const v=zero(V);for(const j of free){v[j]=x%3;x=Math.floor(x/3);}
   Z.piv.forEach((j,i)=>v[j]=pm(Z.F[i][V]-free.reduce((s,k)=>s+Z.F[i][k]*v[k],0)));
   const X=F.map((r,i)=>r.map((x,j)=>non.includes(j)?x+pow*v[i*non.length+non.indexOf(j)]:x));
   for(const pi of gens){
    const T=S(X,pi),C=T.map(r=>piv.map(j=>r[j]));if(minusProd(T,C,X).some(r=>r.some(x=>x%(3*pow))))throw Error("bad certificate");
   }
   ret.push({F:X,piv});
  }
  return ret;
 }
 const dot=(a,b)=>pm(a.reduce((s,x,i)=>s+x*b[i],0));
 const results=[];
 for(const n of A.filter(x=>x.find(y=>y)===1)){
  const b=A.filter(x=>dot(n,x)===0);const Q0=elim(b,3).F.slice(0,2);
  const B=[...W,...Q0.map(r=>Q[0].map((_,i)=>pm(r.reduce((s,x,j)=>s+x*Q[j][i],0))))];
  let x=[null],c=[];
  for(let d=1;d<=4;d++){const next=x.map(r=>lift(B,P,d,r));c.push([next.flat().length,next.filter(r=>r.length).length]);x=next.flat();if(!x.length)break;}
  results.push([n,c]);
 }
 return {results};
};
const {results}=replay();
for(const [n,rows] of results){
 const target=n[2]===0?[[9,1],[27,3],[81,9],[243,27]]
  :!n[0]&&!n[1]?[[9,1],[9,1],[9,1],[9,1]]:[[0,0]];
 if(JSON.stringify(rows)!==JSON.stringify(target))throw Error([n,rows]);
}
```
