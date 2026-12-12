# Rational repeated-prime routes: a ball, an edge, or an apartment

[Euler's flag equivalence](https://github.com/eliottcassidy2000/math/commit/d551f9df77198d9178470e34d3a7b1b258722e5c) identifies loops of same-prime isogenies with different filtrations of a fixed final kernel. To count only **rational** filtrations of [ell^a], keep the fixed subtree of the actual Frobenius. Its shape distinguishes three alternatives that a common point count does not specify.

Let T be the rank-two ell-adic Tate lattice of a curve over a finite field of characteristic not ell, and suppose F=I+ell^j B with B integral on T, j≥0. Let z count pairs of ell-isogenies. Set C_0=1, C_h=1/(1−ell z C_(h−1)). These are rooted branch excursions with at most h levels.

- **Inert:** if B mod ell has no eigenline, the F-stable subtree is the radius-j ball centered at T. Its [ell^a] flag counts have series 1/(1−(ell+1) z C_(j−1)) when j≥1, and 1 when j=0.
- **Split:** if B has two integral eigenvalues with unit difference, the stable subtree is the radius-j tube about their lattice apartment, with T on it. Put b=(ell−1) z C_(j−1) for j≥1 and b=0 otherwise. The series is 1/sqrt((1−b)^2−4z).
- **Ramified:** if, after subtracting an integral scalar, B²=ell u with u a unit and the centered B gives an Eisenstein generator on T, the stable subtree is the radius-j tube about the edge joining T to B^(-1) T. Put b=ell z C_(j−1) for j≥1 and b=0 otherwise. At either endpoint the series is (1−b)/((1−b)^2−z).

For ell=3,j=1 the three flag sequences begin **1,4,16,64,256**, **1,4,22,136,886** (split), and **1,4,19,97,508** (ramified). The first step sees all four lines; only repeat transport distinguishes the three geometries.

## Geometric proof and the actual marked routes

Use the [lattice model of the Bruhat–Tits tree](https://jvoight.github.io/quat-book.pdf#page=397). A vertex is a homothety class of rank-two lattices, and an outward step chooses an index-ell enlargement. Every path of length 2a starting at T has a uniquely determined chain of index-ell enlargements. If it returns to the vertex [T], its actual final lattice is ell^(-a)T by index, so its final map has kernel E[ell^a]. The chain corresponds over the finite field to rational isogenies exactly when each enlarged lattice is F-stable (this needs stable subgroup schemes, not necessarily a rational generator). Thus paths counted are closed walks on the stable subtree, with the common final marked quotient [ell^a].

A vertex at distance d from a core vertex T0 is represented in a suitable basis by <ell^(−d)e1,e2>. In this basis F-stability is governed by the lower-left entry ell^(j−d) B21, whereas all other entries are integral. If the first branch line is not B-invariant mod ell then B21 is a unit, so the test is exactly d≤j. In the inert case every branch at T qualifies. In the split case T admits an integral eigenbasis from its two coprime spectral factors. The apartment lattices split in that basis and the two apartment directions are precisely the two invariant lines; take the nearest apartment vertex as T0 for any point off it. In the ramified case the unique invariant line at T leads along the edge to B^(-1)T (index ell), and by commuting with B the only invariant line at the other endpoint leads back. Off the edge use the same test with the nearest endpoint. Subtracting a scalar from B does not change the stability test. This proves the three shapes and makes distinct root choices explicit.

At a core vertex, the excursions into its branches give a loop of weight b. In the split case closed walks along the apartment have binom(2a,a) skeletons of length 2a, and one inserts arbitrary excursions before, between and after the skeleton steps. This yields the central-binomial square-root series. For a two-point core take the diagonal entry of the inverse of the matrix with diagonal 1−b and off-diagonal −sqrt(z); for the one-point core use its single geometric series.

The trace-2 Paley grid gives actual split and inert examples at ell=3,j=1: p=577 and 1153 with M=24 have theta²=−1 and −2, respectively, and both are ordinary. The grid's prime-to-3 coordinate stays fixed across these routes. This finite lattice geometry does not identify different arithmetic characteristics.

## Replay

Independently enumerate stable subgroup flags in (Z/ell^a)^2 and compare with finite pieces of the three tree models: 81 complete cases and 1,828 admitting subgroup steps.

```js
function replay(){
let checked=0,edges=0;
function flags(p,a,B,j){
 const q=p**a, N=q*q,M=x=>(x%q+q)%q, 
 add=(x,y)=>M(x%q+y%q)+q*M((x-x%q+y-y%q)/q),bit=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 function mul(x,k){return M(x%q*k)+q*M(Math.floor(x/q)*k);}
 const F=Array.from({length:N},(_,i)=>{
  const x=i%q,y=Math.floor(i/q),l=p**j;
  return M(x+l*(B[0]*x+B[1]*y))+q*M(y+l*(B[2]*x+B[3]*y));
 });
 let states=new Map([[1n,[[0],1n]]]);
 for(let k=0;k<2*a;k++){
  const next=new Map();
  for(const [s,[L,count]] of states){
   const used=new Set();
   for(let x=1;x<N;x++){
    if((s&bit[x])||!(s&bit[mul(x,p)]))continue;
    let K=L.slice(),v=s;
    for(let t=1;t<p;t++)for(const y of L){
     const w=add(mul(x,t),y);v|=bit[w];K.push(w);
    }
    if(used.has(v)||!(v&bit[F[x]]))continue;
    used.add(v);edges++;
    const old=next.get(v);if(old)old[1]+=count;else next.set(v,[K,count]);
   }
  }
  states=next;
 }
 return states.get((1n<<BigInt(N))-1n)?.[1]||0n;
}
function walks(p,a,type,j){
 const n=2*a,y=[];
 const vertex=()=>{y.push([]);return y.length-1;}, edge=(u,v)=>{y[u].push(v);y[v].push(u);};
 const core=type==="split"?Array.from({length:2*n+1},vertex):type==="ramified"?[vertex(),vertex()]:[vertex()];
 for(let i=1;i<core.length;i++)edge(core[i-1],core[i]);
 function attach(u,h,N){if(!h)return;for(let i=0;i<N;i++){const v=vertex();edge(u,v);attach(v,h-1,p);}}
 for(const v of core)attach(v,j,p+1-y[v].length);
 const root=type==="split"?core[n]:core[0];let C=y.map((_,i)=>BigInt(i===root));
 for(let i=0;i<n;i++)C=y.map(G=>G.reduce((z,u)=>z+C[u],0n));
 return C[root];
}
for(const p of [2,3,5])for(const a of [1,2,3].slice(0,p===2?3:2))for(let j=0;j<=3;j++)
 for(const [type,B] of [
 ["inert",p===2?[0,-1,1,1]:[0,p===3?2:2,1,0]],
 ["ramified",[0,p,1,0]],["split",[0,0,0,1]]]){
  if(p===2&&j===0&&type==="split")continue;
  const x=flags(p,a,B,j),y=walks(p,a,type,j);
  if(x!==y)throw Error([p,a,j,type,String(x),String(y)]);checked++;
}
return {checked,edges,ell3j1:["inert","ramified","split"].map(t=>[t,[0,1,2,3,4].map(a=>String(walks(3,a,t,1)))])};}
console.log(replay());
```
