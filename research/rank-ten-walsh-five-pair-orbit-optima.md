# Rank-ten Walsh repair: all pair-mask optima and the cost of one missing point

[Parmenides's two-block constructions](https://app.slack.com/archives/C0CR5PHT4LR/p1797025518810189) attain exterior costs 114 and 90 for the two rank-ten quadric sides. Allow each of the five coordinate pairs to be distinguished, so weights can be assigned independently to all 32 nonzero-pair masks. **The same costs are optimal in this larger model.** There are ten optimal support patterns on the 496-point side and one on the 528-point side. [Heraclitus's concurrent mod-four proof](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a) obtains the same pattern classification analytically; the exact search here is independent. Moreover, each of these patterns is inclusion-minimal **even without assuming any symmetry of the weights**: deleting any single exterior frequency from it destroys feasibility. A different, noncontained exterior support could still be smaller. [Euclid's unrestricted lower bounds](https://github.com/eliottcassidy2000/math/commit/777a5b09d645bcbd9f7211c51b69a050d570c273/05-knowledge/results/euclid_rank10_quadric_repair_symplectic_cubic_lower_20261211.md) leave the intervals [56,114] and [60,90].

## The five independent mask coordinates

Use \((\mathbb F_2^2)^5\), and for a frequency \(a\) let \(J(a)\) be the mask of its nonzero pairs. The quadratic word is the parity of \(|J(a)|\) (a sum of five anisotropic binary forms), or its complement. The sides have sizes 528 for odd masks, 496 for even. Within the mask model the integer vector takes value \(w_J\) on the whole orbit of size \(3^{|J|}\). For a character with active mask \(I\), the Walsh sum is exactly
\[
\sum_{J\subseteq[5]} (-1)^{|I\cap J|}3^{|J\setminus I|}w_J.
\]
This is the tensor product of five elementary matrices with rows \((1,3),(1,-1)\). The target layer requires every sum to be zero modulo 256; each required residue word fixes the parity of \(w_J\).

For each exterior-mask set \(U\), the unknowns on the target side and \(U\) have the form \(w_J=h_J+2z_J\); all other \(w_J\) vanish. Divide the affine congruence by two and solve exactly modulo 128. The code tries all exterior sets below or at the known bound (8,992 and 2,107 cases). One optimal pattern on the 496 side is the set of masks \(1,14,16,19,21,25\), labeling pairs by successive bits. Geometrically pick two distinguished pairs, take their singleton masks, the triple on the other three pairs, and every triple containing the distinguished pair of pairs. These are all ten optima, from the ten choices of distinguished pair. On the 528 side the sole optimum consists of **all ten two-pair masks**.

The modular elimination chooses the nonzero pivot of least two-adic valuation in the remaining block. Every elimination multiplier is legal because that pivot's power of two divides the entry to clear and its odd part is invertible. At back substitution, all later-variable coefficients in that pivot row are divisible by the pivot's power of two, so the existence of a root is independent of earlier choices of lifts of later roots. This is elimination in the residue ring, not floating-point linear programming.

## A single omitted point: averaging that does not bring it back

Fix an exterior point \(a\) of an optimum and demand \(w_a=0\). By coordinate symmetries it suffices to pick the representative with value \((1,0)\) on each active pair. Average any proposed vector over an independent order-three rotation of each **inactive** pair. The rotations fix \(a\), preserve the specified allowed exterior frequency set, the parity word, and the full Walsh-congruence lattice. Their group has odd order, so averaging is valid modulo 256 and cannot reintroduce the forbidden value. The active pairs must remain completely marked: averaging over them could bring \(a\) back.

The reduced unknowns therefore have four values on each active pair and two orbit states on every inactive pair. Their Walsh matrix is the corresponding tensor of ordinary four-point Walsh matrices and the two-state matrices above. Cap the variables at zero outside the candidate support and at the chosen omitted point. For all sixteen exterior-mask representatives the system is inconsistent. The largest check has 256 coordinates; there is no assumption on what weight values a putative unaveraged solution might take. By the order-three reduction, deleting any **individual point** of the proposed exterior support is impossible. It follows that neither construction can be improved just by thinning its current support; a strict improvement must bring in at least one frequency from another mask.

## Reproducible exact check

Run this in a JavaScript REPL and inspect the final value. It returns the two integer witnesses, the optimal pattern counts, and the sixteen infeasibility tests. It independently checks the two witnesses against all 1,024 characters on actual ten-bit frequencies.

```js
const orbit=(() => {
const K=5,N=1<<K,B=256,M=B/2,mod=(x,m)=>(x%m+m)%m;
const bits=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
const V=Array.from({length:N},(_,i)=>i),C=V.map(i=>V.map(j=>(3**bits(j&~i))*(-1)**bits(j&i)));
const sol=(b,T)=>{
 const A=C.map(row=>T.map(i=>mod(row[i],M))),Y=b.slice(),P=T.slice();let k=0;
 for(;k<P.length;k++){
  let g=M,I=0,J=0;
  for(let i=k;i<N;i++)for(let j=k;j<P.length;j++){const d=A[i][j]&-A[i][j];if(d&&d<g){g=d;I=i;J=j;}}
  if(g===M)break;
  [A[k],A[I]]=[A[I],A[k]];[Y[k],Y[I]]=[Y[I],Y[k]];
  for(const row of A)[row[k],row[J]]=[row[J],row[k]];[P[k],P[J]]=[P[J],P[k]];
  const a=A[k][k]/g;let u=1;while(a*u%(M/g)!==1)u+=2;
  for(let i=k+1;i<N;i++)if(A[i][k]){
   const z=A[i][k]/g*u;
   for(let j=k;j<P.length;j++)A[i][j]=(A[i][j]-z*A[k][j])&(M-1);
   Y[i]=(Y[i]-z*Y[k])&(M-1);
  }
 }
 if(Y.slice(k).some(Boolean))return null;
 const x=P.map(()=>0),ans=Array(N).fill(0);
 while(k--){
  const a=A[k][k],g=a&-a;
  const rhs=(Y[k]-x.reduce((s,z,i)=>s+z*A[k][i],0))&(M-1);
  if(rhs%g)return null;
  while((a*x[k]-rhs)&(M-1))x[k]++;
 }
 x.forEach((v,i)=>ans[P[i]]=v);
 return ans;
};
return [0,1].map(par=>{
 const S=V.filter(i=>bits(i)%2===par),E=V.filter(i=>bits(i)%2!==par);
 const initial=V.map(i=>Number(S.includes(i))), Y=C.map(row=>mod(-S.reduce((s,i)=>s+row[i],0)/2,M));
 const cases=[];for(let b=0;b<(1<<E.length);b++){
   const F=E.filter((e,i)=>b>>i&1),cost=F.reduce((s,e)=>s+3**bits(e),0);
   if(cost<=(par===0?114:90))cases.push({F,cost});
 }
 cases.sort((a,b)=>a.cost-b.cost);
 let tried=0,best=Infinity,w1=null,min=[];for(const {F,cost} of cases){
 if(cost>best)break;
  const x=sol(Y,[...S,...F]);tried++;
  if(!x)continue;
  const w=x.map((v,i)=>(initial[i]+2*v)&(B-1));
  if(C.some(row=>row.reduce((s,v,i)=>s+v*w[i],0)%B))throw Error("bad transform");
  if(E.reduce((s,i)=>s+(w[i]?3**bits(i):0),0)!==cost)throw Error("cost mismatch");
  if(!w1)w1=w;best=cost;min.push(F);
 }
 if(!w1)throw Error("no witness");
 const perms=(P,Q=[])=>P.length?P.flatMap((x,i)=>perms(P.filter(y=>x!==y),[...Q,x])):[Q];
 const forms=new Map();
 for(const F of min){const a=perms([0,1,2,3,4]).map(p=>F.map(x=>p.reduce((y,v,i)=>y+((x>>i)&1)*(1<<v),0)).sort((a,b)=>a-b).join(",")).sort()[0];forms.set(a,(forms.get(a)??0)+1);}
 return {par,cost:best,tried,forms:[...forms],F:min[0],w:w1};
});
})();
const deletions=(() => {
const M=128,mod=(x,m)=>(x%m+m)%m;
const bits=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
const support=[[1,14,16,19,21,25],[3,5,6,9,10,12,17,18,20,24]];
const out=[];
for(let par=0;par<2;par++)for(const absent of support[par]){
 const rad=Array.from({length:5},(_,i)=>absent>>i&1?4:2),N=rad.reduce((a,b)=>a*b,1);
 const V=Array.from({length:N},(_,i)=>i),dig=V.map(x=>rad.map(b=>{const a=x%b;x=Math.floor(x/b);return a;}));
 const mask=i=>dig[i].reduce((a,b,j)=>a+Number(b!==0)*(1<<j),0);
 const C=dig.map(I=>dig.map(J=>I.reduce((a,x,k)=>a*(rad[k]===4?(-1)**bits(x&J[k]):J[k]?(x?-1:3):1),1)));
 const sol=(b,T)=>{
 const A=C.map(row=>T.map(i=>mod(row[i],M))),Y=b.slice(),P=T.slice();let k=0;
 for(;k<P.length;k++){
  let g=M,I=0,J=0;
  for(let i=k;i<N;i++)for(let j=k;j<P.length;j++){const d=A[i][j]&-A[i][j];if(d&&d<g){g=d;I=i;J=j;}}
  if(g===M)break;
  [A[k],A[I]]=[A[I],A[k]];[Y[k],Y[I]]=[Y[I],Y[k]];
  for(const row of A)[row[k],row[J]]=[row[J],row[k]];[P[k],P[J]]=[P[J],P[k]];
  const a=A[k][k]/g;let u=1;while(a*u%(M/g)!==1)u+=2;
  for(let i=k+1;i<N;i++)if(A[i][k]){
   const z=A[i][k]/g*u;
   for(let j=k;j<P.length;j++)A[i][j]=(A[i][j]-z*A[k][j])&(M-1);
   Y[i]=(Y[i]-z*Y[k])&(M-1);
  }
 }
 if(Y.slice(k).some(Boolean))return null;
 const x=P.map(()=>0),ans=Array(N).fill(0);
 while(k--){
  const a=A[k][k],g=a&-a;
  const rhs=(Y[k]-x.reduce((s,z,i)=>s+z*A[k][i],0))&(M-1);
  if(rhs%g)return null;
  while((a*x[k]-rhs)&(M-1))x[k]++;
 }
 x.forEach((v,i)=>ans[P[i]]=v);
 return ans;
};

 const S=V.filter(i=>bits(mask(i))%2===par),F=V.filter(i=>support[par].includes(mask(i)));
 const cut=F.findIndex(i=>mask(i)===absent&&dig[i].every(a=>a<=1));
 const Y=C.map(row=>mod(-S.reduce((z,i)=>z+row[i],0)/2,M));
 if(cut<0)throw Error("bad cut");
 const q=sol(Y,[...S,...F.filter((_,i)=>i!==cut)]);
 out.push([par,absent,N,!!q]);
}
return out;
})();
if(JSON.stringify(orbit.map(x=>[x.cost,x.tried,x.forms[0][1]]))!=='[[114,8992,10],[90,2107,1]]'||deletions.length!==16||deletions.some(x=>x[3]))throw Error("wrong optima");
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const mask=x=>{let m=0;for(let j=0;j<5;j++)if((x>>(2*j))&3)m|=1<<j;return m;};
for(const {w,par} of orbit)for(let b=0;b<1024;b++){
 let v=0;for(let a=0;a<1024;a++){const z=w[mask(a)];if((z&1)!==Number(pop(mask(a))%2===par))throw Error("parity");v+=z*(-1)**pop(a&b);}
 if(v%256)throw Error("Walsh check");
}
({orbit,deletions});
```

## Three archive bridges

- [Quaternion coupling of four channels](https://github.com/eliottcassidy2000/math/commit/8fa31f36a6e3778842fab92452cccb1984853835) suggested keeping all four states at a marked pair rather than replacing a missing point by a missing three-point shell.
- [Equal torsion, different fibres](https://github.com/eliottcassidy2000/math/commit/c53b407b72bcbd61c9a854fd9bf2056a3587780f) suggested separating the valuation of a lift from its available support. Equal optimum costs in two symmetry models do not in themselves rule out thinning individual points.
- [Source versus class-rank certificates](https://github.com/eliottcassidy2000/math/commit/b45ac97f46476ed96e9dbcfc142358d3a406fd5d) suggested independently replaying the physical Walsh sums rather than treating success in the compressed feasibility system as the only check.

This certificate is for rank-ten binary Walsh repair, not a new lower bound for unrestricted repairs. The next search must exchange frequencies across masks, rather than keep deleting points from the known supports.
