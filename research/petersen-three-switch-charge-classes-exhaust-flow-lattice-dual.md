# The three Petersen switch charges exhaust the full flow-lattice dual

The [three-switch unit-segment chart](https://github.com/eliottcassidy2000/math/blob/ae11f00a7370f14368d403cf021c1e0f81a7d8d4/research/hardy-petersen-double-triple-minimum-crossings-and-three-switch-energy.md) has 13,689 charge carry classes, and the [sharp gap census](https://github.com/eliottcassidy2000/math/blob/521efc18a8ef281245220c165e1902e0324461d2/research/hardy-petersen-double-triple-sharp-integral-energy-gap.md) finds worst integer-flow premium 1394/351. This is already the sharp premium for **every integral vertex-divergence demand on the same split graph**, not only demands on the three switch pairs. The continuous squared covering radius is larger: **349/78**, with excess over that discrete worst case exactly 353/702. Resistances remain one per segment, not Euclidean drawing lengths.

## The finite quotient is the whole dual

Orient the 21 segments, and let Λ be the lattice of integer circulations with its Euclidean edge norm. Let P be the orthogonal projection onto the real circulation space. A spanning tree gives an integer basis of six fundamental circuits, with the identity on the six chords. Thus restrictions of integer edge-coordinate functionals are all the integer functionals on Λ; equivalently P(Z^21)=Λ*. The Gram matrix G of this basis has determinant **13,689** (the replay gives the matrix and checks its exact adjugate), so Λ*/Λ has that order.

For an integral divergence vector of zero sum, choose any integer flow g with that divergence, using the spanning tree if needed. The least real-energy flow is g−Pg. All integral flows for this demand form g+Λ, hence the integer premium is precisely the squared distance of Pg to Λ. A different particular g changes Pg by an element of Λ. The map from integer switch charges to Λ*/Λ has kernel exactly the charges with an integral real minimizer: Pg in Λ if and only if g−Pg is integral. The previously checked congruences give kernel index 13,689, so the map is onto. Indeed the charge quotient also identifies Λ*/Λ as Z/39 × Z/351 (hence identifies the ordinary graph critical group of the split network). The worst discrete error and its full distribution over dual classes are therefore already present in the switch experiment. No choice of a different integral divergence demand can exceed the reported maximum.

## Continuous comparison by projecting the cube

Let V be Λ's central Voronoi cell. The following direct argument is consistent with [Amini's flow-lattice Voronoi description](https://arxiv.org/abs/1007.2456). Membership in V is equivalent to

    |<x,c>| ≤ |c|/2 for every signed simple circuit c,

where |c| is its edge count. Necessity uses these circuits as lattice vectors. Conversely any integral circulation is a sum of signed simple circuits conformal to its signs, so the circuit inequalities imply |<x,z>|≤||z||₁/2≤||z||²/2 for every integral circulation z, the full Voronoi test.

The same conformal decomposition with nonnegative real weights works for every real circulation y. Thus those inequalities are equivalent to <x,y>≤||y||₁/2 for all real circulations y. The right side is the support function of the orthogonal image of the edge cube [−1/2,1/2]^21. Consequently V is exactly that projected cube. The squared radius is obtained at a projected corner, by convexity of the squared norm.

With circuits written as columns of C, at a corner s/2 (s an edge sign vector) the squared norm is

    ((Cᵀs)ᵀ adj(G) (Cᵀs))/(4 det G).

A Gray-code scan fixes the first sign to +1, using central symmetry to omit its negative, and checks the remaining 2^20 corners with exact integer quadratic forms. The maximum numerator is 244,998, attained by 120 sign vectors counting both global signs. This yields 349/78. The larger continuous maximum is not a missing integer charge class: the charge classes already fill the dual, but points of the ambient real torus need not belong to the dual.

## Exact replay

~~~js
const E=[[0,9],[1,9],[2,6],[2,8],[3,5],[3,7],[4,9],[5,8],[6,7],[0,10],[10,8],[1,11],[11,5],[1,12],[12,6],[2,13],[13,4],[0,14],[14,7],[3,15],[15,4]];

const n=16,M=E.length,AL=Array.from({length:n},()=>[]);
E.forEach(([a,b],i)=>{AL[a].push([b,i,1]);AL[b].push([a,i,-1]);});
const Q=[0],parent=Array(n).fill(null),col=Array(n).fill(null);col[0]=0;
let bip=true;
for(let i=0;i<Q.length;i++)for(const [v,j,sg] of AL[Q[i]]){
 if(col[v]===null){col[v]=col[Q[i]]^1;Q.push(v);parent[v]=[Q[i],j,sg];}
 else if(col[v]===col[Q[i]])bip=false;
}
const tr=new Set(parent.filter(Boolean).map(x=>x[1])),CB=[];
for(let e=0;e<M;e++)if(!tr.has(e)){
 const [a,b]=E[e],v=Array(M).fill(0);v[e]=1;
 for(let x=a;x!==0;){const [p,j,sg]=parent[x];v[j]+=sg;x=p;}
 for(let x=b;x!==0;){const [p,j,sg]=parent[x];v[j]-=sg;x=p;}
 CB.push(v);
}
for(const v of CB){let d=Array(n).fill(0);E.forEach(([a,b],i)=>{d[a]+=v[i];d[b]-=v[i]});if(d.some(Boolean))throw "cycle";}
const r=CB.length,G=CB.map(x=>CB.map(y=>x.reduce((s,a,j)=>s+a*y[j],0)));
function dtm(a){
 const n=a.length;
 if(n===0)return 1;
 return a[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*dtm(a.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
}
const D=dtm(G),adj=G.map((r,i)=>r.map((_,j)=>((i+j)%2?-1:1)*dtm(G.filter((_,k)=>k!==j).map(r=>r.filter((_,l)=>l!==i)))));
if(G.some((a,i)=>adj.some((_,j)=>a.reduce((s,x,k)=>s+x*adj[k][j],0)!==(i===j?D:0))))throw "inverse";
function solve(){
 const y=CB.map(c=>c.reduce((s,t)=>s+t,0));let prev=0,best=-1,count=0,chosen=0;
 for(let k=0;k<(1<<(M-1));k++){
  const mask=k^(k>>1);
  if(k){const ch=mask^prev,id=31-Math.clz32(ch)+1,sg=(mask&ch)?-2:2;
   for(let j=0;j<r;j++)y[j]+=sg*CB[j][id];}
  let f=0;
  for(let i=0;i<r;i++)for(let j=0;j<r;j++)f+=y[i]*adj[i][j]*y[j];
  if(f>best){best=f;count=0;chosen=mask;}
  if(f===best)count++;
  prev=mask;
 }
 return {best,count,chosen};
}
const res=solve();
if(D!==13689||bip||res.best!==244998||res.count!==60||res.chosen!==791)throw "radius";
console.log({D,bip,res});
~~~
