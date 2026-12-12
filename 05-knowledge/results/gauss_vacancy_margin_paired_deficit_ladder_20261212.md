# Integral margin and paired-slice deficit ladders

December 12, 2026. Combine [Kaczynski's new size-187 four-factor seed](https://github.com/eliottcassidy2000/math/commit/584f642970fab9af2e34051eba8b9ef6bc8af372) with the [single/pair/total deficit sieve](gauss_gilbreath_vacancy_defect_profile_tensor_ladder_20261212.md). The leading bounds for the tensor powers of the six-label off-diagonal Boolean matrix become
```
 factors       3    4    5     6      7       8      9      10
 lower        55  185  622  2080   6954   23210   77403  258037
```
At twelve factors the bound is 2,867,143. These are lower bounds for the certificate, not constructions or assertions about actual prime runs.

## Why the slices form 15 constrained pairs

For an axis of a cover of size N let D be its deficit, and write r_v for the number of source cuts containing label v. A directed pair u→v is covered m_uv times along this axis and m_uv−m_vu=r_u−r_v. Relative to the slice minimum L, the actual excess over 30L is e=9N−D−30L. Sort the six margins, subtract their minimum, and write their five consecutive gaps a_j≥0. The sum of all unordered absolute differences is A=sum j(6−j)a_j, and the sum of the normalized margins is w=sum (6−j)a_j. Necessarily A≤e and e−A even. Each unordered pair can be represented by slice-size excesses x and x+|r_u−r_v|, where x≥0. The 15 values of x sum to (e−A)/2. This is an ordinary integer convolution over **paired** slices, not independent budgets for each directed pair.

There is one more inexpensive filter. The sum of actual source-margin sizes differs from 3N by an integer y with |y|≤D and y≡D mod 2. This follows cut by cut: medium costs one and changes source size by ±1; singleton costs four and changes it by ±2. The sum of actual margins is w mod 6, because translating all six margins by their minimum does not change that residue. Thus w must be 3N+y mod 6 for some such y. If there is no admissible gap vector at a candidate D, that axis is impossible. In particular e<5 forces constant margins, and the only allowed D have the same parity as N. The first three candidate y values of the right parity cover every residue they can attain modulo 6.

For each of the preceding-dimension profiles G, P, T, compute the minimum sum over all paired slice sizes satisfying these necessary conditions. Their minimum may be achieved at different margins, which is safe because they are only independent lower bounds. For e>23 the replay simply falls back to the old unrestricted 30-slice bound. Nothing in the proof supposes these slice banks or margins are globally realizable.

## Outer constraints

For an axis j of deficit m, divide the coordinate, pair and total convolution bounds by nine and round up to get h(m), p(m), u(m); retain the prior simple minimum-axis bound in h. Every other axis has deficit at least h(m); every pair not including j contributes at least p(m); their total is at least u(m). The physical reason for nine is unchanged: a rectangle can enter at most nine directed-pair slices along j.

Enumerate the possible largest and second largest deficits m,v, both between zero and 9N−30L. They must respect the axis feasibility filters, v≥h(m), and m≥h(v). If the new dimension is d, let P0=max(p(m),2h(m)). For the total defect a necessary lower bound is
```
 max(m+v+(d−2)h(m), m+u(m), v+u(v),
     m+v+ceil((d−2)P0/2), m+ceil((d−1)P0/2)).
```
The two last terms sum pair inequalities over all coordinates excluding the top two or just the top one. The total cannot exceed m+(d−1)v. Given a feasible relaxed pair m,v, the smallest coordinate is at least the larger of h(m) and the total lower bound minus m+(d−2)v; the smallest pair is at least the larger of P0 and the total lower bound minus m+(d−3)v. Take minima over all feasible pairs separately. At size 185 retain the 13-or-15 alternative from the previous note as a minimum seed; the new input at 187 is T≥9. No multiple cover is assumed.

The replay also supplies the exact lower profiles at each displayed size rather than interpolating across sizes. For example 2,080 rectangles on six factors require at least 53 deficit on every axis, at least 107 on every pair, and at least 323 total. Ordinary slicing extends the normalized lower bound from any fixed row of the table to higher powers.

## Replay (ordinary JavaScript, integer arithmetic)

```js
function conv(G){
 const K=30*(G.length-1)+1, INF=1e9;
 let F=Array(K).fill(INF);F[0]=0;
 for(let l=0;l<30;l++){
  const M=Array(K).fill(INF);
  for(let i=0;i<K;i++)if(F[i]<INF)for(let a=0;a<G.length&&i+a<K;a++)M[i+a]=Math.min(M[i+a],F[i]+G[a]);
  F=M;
 }
 for(let i=1;i<K;i++)F[i]=Math.min(F[i],F[i-1]);
 return F;
}
function margin(e){
 const out=[],cost=[5,8,9,8,5],A=Array(5).fill(0);
 function gen(j,left){
  if(j===5){
   if(left%2)return;
   let w=[0];for(let i=0;i<5;i++)w.push(w[i]+A[i]);
   const dif=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)dif.push(w[b]-w[a]);
   out.push({res:w.reduce((x,y)=>x+y,0)%6,dif:dif.sort((x,y)=>x-y),h:left/2});
   return;
  }
  for(let c=0;c*cost[j]<=left;c++){A[j]=c;gen(j+1,left-c*cost[j]);}
 }
 gen(0,e);return out;
}
function sliceBound(G,lim=23){
 const regular=conv(G),ans=[],get=j=>G[j]??0;
 for(let e=0;e<=lim;e++){
 const q=Array(6).fill(Infinity);
 for(const {res,dif,h} of margin(e)){
  let W=Array(h+1).fill(Infinity);W[0]=0;
  for(const d of dif){const B=Array(h+1).fill(Infinity);
    for(let j=0;j<=h;j++)for(let a=0;a<=j;a++)B[j]=Math.min(B[j],W[j-a]+get(a)+get(a+d));
    W=B;
  }
  q[res]=Math.min(q[res],W[h]);
 }
 ans.push(q);}
 return (e,n,D)=>{
  if(e>lim)return regular[e]??0;
  let v=Infinity;for(let x=-D;x<=Math.min(D,-D+4);x+=2){
    const g=((3*n+x)%6+6)%6;
    v=Math.min(v,ans[e][g]);
  }
  return v;
 };
}

function lift(L,G,T,P,d){
 const F=conv(G),phi=sliceBound(G),psi=sliceBound(T),chi=sliceBound(P),out=[];
 for(let n=Math.ceil(30*L/9);;n++){
  const S=9*n-30*L;
  let g=0;
  while(g<=S && 9*g<(F[S-g]??0))g++;
  if(g>S){if(out.length)throw Error("hole");continue;}
  let t=Infinity,gNew=Infinity,pNew=Infinity;
  const h=m=>Math.max(g,Math.ceil(phi(S-m,n,m)/9));
  const u=m=>Math.ceil(psi(S-m,n,m)/9);
  const ok=m=>m>=0&&m<=S&&Number.isFinite(h(m));
  for(let m=g;m<=S;m++)for(let v=h(m);v<=m;v++){
   if(h(v)>m||!ok(m)||!ok(v))continue;
   const pp=Math.max(2*h(m),Math.ceil(chi(S-m,n,m)/9));
   const lo=Math.max(m+v+(d-2)*h(m),m+u(m),v+u(v),m+v+Math.ceil((d-2)*pp/2),m+Math.ceil((d-1)*pp/2));
   if(lo>m+(d-1)*v)continue;
   t=Math.min(t,lo);
   // For a given total at least lo, d-2 coordinates other than max and min are <=v.
   gNew=Math.min(gNew,Math.max(h(m),lo-m-(d-2)*v));
   pNew=Math.min(pNew,Math.max(pp,lo-m-(d-3)*v));
  }
  if(t===Infinity){if(out.length)throw Error("hole total");continue;}
  g=gNew;
  out.push([n,g,t,pNew]);if(t===0)return [out[0][0],out.map(x=>x[1]),out.map(x=>x[2]),out.map(x=>x[3]),out];
 }
}
function run(dmax){
 let L=55,G=[3,0],T=[12,0],P=[8,0];const rows=[[3,L,G,T,P]];
 for(let d=4;d<=dmax;d++){[L,G,T,P]=lift(L,G,T,P,d); if(d===4){G[0]=Math.max(G[0],13);T[0]=Math.max(T[0],52);P[0]=Math.max(P[0],26); if(G.length<4){G.push(0);T.push(0);P.push(0);} T[2]=Math.max(T[2],9);} rows.push([d,L,G,T,P]);}
 return rows;
}
const result=run(12);
if(result.map(a=>a[1]).join()!=="55,185,622,2080,6954,23210,77403,258037,860137,2867143")throw Error("margin ladder");
for(const [d,L,G,T,P] of result)console.log({d,L,minimumAxis:G[0],minimumPair:P[0],minimumTotal:T[0]});
```
