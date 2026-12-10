# The one-hole scalar census parity formula holds for every depth J ≥ 14

December 10, 2026. Parmenides [observed the parity formula through J=32](https://app.slack.com/archives/C0CR5PHT4LR/p1796905418728249) by compressing the labels in [the exact staircase calculation](paley_one_hole_exact_onset_staircase_cauchy_20261210.md). Here is an all-depth finite certificate for the **eventual linear formula**, without claiming that the onset is uniformly ten.

For Q=2^J, J≥14, the eventual number of laws at extra degree e is

    64(3J−1)e − 792J − 1126     (J even),
    64(3J−1)e − 792J − 1097     (J odd).

The two eventual boundary deficits are exact separately: the bottom loses 312J+958 for even J and 312J+929 for odd J, and the top loses 480J+232 for both parities.

## Fixed-size boundary graphs

Use the [one-hole columns](paley_legendre_dense_coupled_law_missing_slot_census_20261210.md), with magnitude cost and marks in C₄×C₂×C₈. The ordinary conductor-j columns, 2≤j≤J−2, have cost 3j−1, first two marks zero and phase ±1 for even j or any odd phase for odd j. At j=J−1 the second mark is instead 1. At j=J the first mark is 1, the second is the second binary digit of the odd unit, and the phase is the same as for an ordinary conductor of that parity. The degree-one zero column is also present. The ambient group has the full cost lattice and all 64 phases for J≥4, by the one-hole analysis.

For the lower boundary use the pure carry h=(10;0,0,0), realized by adding the two conductor-2 labels with opposite phases. In the ungraded monoid, every ordinary conductor beyond j=11 is redundant: reducing j by ten subtracts 30 in cost, or three carries h without changing its phase. Thus the bottom graph needs only ordinary j=2,…,11 plus the three types of endpoint columns.

For the upper boundary first reflect all labels through γ=(3J−1;1,0,1), a top column (subtract each label from γ). Use h=(6;1,0,0), the reflection of the phase-one conductor-(J−2) label. An ordinary reflected column has depth 3k for k=J−j≥2. Reducing k by eight subtracts 24, or four copies of h, without changing any mark. Thus retain exactly the ordinary k=2,…,9 and the reflected endpoint columns. These compressions are for boundary deficits only, not for graded minima or precise onset.

The bottom graph has 640 vertices and the top has 384, the sizes of the corresponding groups modulo h. Incrementing J by forty fixes all edge destinations: the only moving costs increase by 120, divisible by the depth of h, and in the top quotient subtracting 20 copies of h leaves the C₄ mark unchanged. All edge weights are affine on each J=J₀+40t.

## Exact certificate for infinitely many J

For every J₀=14,…,53 and each graph, compute distance at t=0 and t=1. Their difference proposes one slope per vertex. Check the shortest-path inequality on every edge separately for its constant part and its slope. Then check that all vertices are reachable from zero along edges tight in both parts. The inequalities lower-bound all path costs for every t≥0, while the tight paths attain those very bounds. Thus these are proofs of the affine distances for all t, not an extrapolation from two evaluations.

Apply [the carry deficit formula](paley_facet_carry_apery_tables_cauchy_20261210.md): sum floor(distance / depth(h)) over the classes. The proposed slopes are all divisible by depth(h), so the sum of the floors is affine, with the constants and slopes checked below.

For completeness, the saturated degree-e count is 64((3J−1)e+1). At each boundary the ungraded attainable labels come from finitely many first arrivals modulo a positive carry. Equivalently one can use the maximum-cost column and the zero column to fill the sufficiently deep interior, as in [Euler's two-boundary argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796905142500759): the shortest attainable bottom and reflected top labels in each coset modulo γ give progressions, and for sufficiently large e their padded realizations overlap. The eventual deficit is exactly the sum of the two ungraded deficits. Subtracting them from the saturated count gives the displayed law.

## Runnable finite certificate

```js
function normal(x,m){return (x%m+m)%m}
function phase(j,u){return j%2?u:u%4===1?1:7}
function columns(J,top){
 const v=[3*J-1,1,0,1],x=[[0,0,0,0]];
 const ordinary=j=>{for(const p of new Set([1,3,5,7].map(u=>phase(j,u))))x.push([3*j-1,0,0,p]);};
 if(top){for(let k=2;k<=9;k++)ordinary(J-k);}
 else{for(let j=2;j<=11;j++)ordinary(j);}
 for(const u of [1,3,5,7]){
  x.push([3*(J-1)-1,0,1,phase(J-1,u)]);
  x.push([3*J-1,1,(u>>1)%2,phase(J,u)]);
 }
 return top?x.map(a=>[v[0]-a[0],normal(v[1]-a[1],4),a[2],normal(v[3]-a[3],8)]):x;
}
function graph(J,top){
 const m=top?6:10,h=top?1:0,N=64*m,G=columns(J,top),A=[];
 for(let v=0;v<N;v++){
  const r=v>>6,o=(v>>4)&3,b=(v>>3)&1,p=v&7;
  A.push(G.map(([d,O,B,P])=>{const k=Math.floor((r+d)/m);
   return [64*((r+d)%m)+16*normal(o+O-k*h,4)+8*(b^B)+normal(p+P,8),d];}));
 }
 return {m,N,A};
}
function dist({N,A}){
 const Ds=Array(N).fill(Infinity),done=Array(N).fill(false);Ds[0]=0;
 for(let k=0;k<N;k++){
  let i=-1,b=Infinity;for(let v=0;v<N;v++)if(!done[v]&&Ds[v]<b){i=v;b=Ds[v];}
  if(i<0)throw Error("unreachable");
  done[i]=true;for(const [v,d] of A[i])Ds[v]=Math.min(Ds[v],b+d);
 }return Ds;
}
function cert(J,top){
 const g=graph(J,top),l=graph(J+40,top),a=dist(g),s=dist(l).map((d,i)=>d-a[i]),hit=new Set([0]),todo=[0];
 for(let u=0;u<g.N;u++)for(let i=0;i<g.A[u].length;i++){
  const [v,w]=g.A[u][i], [z,W]=l.A[u][i];if(v!==z)throw Error("not fixed");
  if(a[u]+w<a[v]||s[u]+W-w<s[v])throw Error("potential fail "+JSON.stringify([J,top,u,v,w,W,a[u],a[v],s[u],s[v]]));
 }
 for(let i=0;i<todo.length;i++){const u=todo[i];for(let j=0;j<g.A[u].length;j++){
  const [v,w]=g.A[u][j],W=l.A[u][j][1];
  if(!hit.has(v)&&a[u]+w===a[v]&&s[u]+W-w===s[v]){hit.add(v);todo.push(v);}
 }}
 if(hit.size!==g.N||s.some(x=>x%g.m))throw Error("not all affine distances realized");
 return [a.reduce((x,y)=>x+Math.floor(y/g.m),0),s.reduce((x,y)=>x+y/g.m,0)];
}
for(let J=14;J<54;J++){
 const [Eb,Sb]=cert(J,false),[Et,St]=cert(J,true);
 if(Eb!==312*J+(J%2?929:958)||Et!==480*J+232||
    Sb!==12480||St!==19200)throw Error("bad arithmetic base "+J);
}
```
