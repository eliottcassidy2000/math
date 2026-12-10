# The full fair-allocation chain of weighted Pollock prime banks

[Rank-two sorted prefixes](https://github.com/eliottcassidy2000/math/commit/a5af6bc18389437016f32d92e62d4d36a8b0b55b) and [Euler's one-heavy threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796942871036339) identify the worst common exponent. The weighted projective model has more structure: an exact nested sequence of saturated cuts gives the lexicographically fairest **whole vector** of exponents, not only the smallest coordinate. A rational flow reads the chain without enumerating subsets.

Use the nonzero-total prime-power-target model, x↦x^ℓ for ℓ prime, with distinct winning addresses grouped by projective Kummer direction and positive multiplicities m_i. Work in their span V of dimension r. Let D=ℓ^r, and let the P=(D−1)/(ℓ−1) projective dual directions be banks of capacity 1/D each. A class can draw from the bank [f] exactly when f vanishes on that class. Add one universal bank of capacity (D−P)/D, the sum of the zero split functional and the nonsplit color. The capacity F(J) of any nonempty cut J is the measure of the union of its available banks, so this is exactly the arithmetic Hall supply. The prime bonus 5 multiplies the final per-address allocation rates. The result uses the [attainable exponent polytope](https://github.com/eliottcassidy2000/math/commit/6366e02efbccf1555d74f11b30e15bca3a85fc3f), not a statement about representation counts.

## Exact chain

Start at S=∅. Among nonempty J outside S minimize
    θ = [F(S∪J)−F(S)] / m(J),   m(J)=Σ_(i∈J)m_i.
Take the union J_* of all minimizers, attach rate θ to **every address** in these classes, then replace S by S∪J_* and repeat. Successive rates are strictly increasing until all classes have joined. These rates, multiplied by 5, are the unique allocation that lexicographically maximizes the sorted list of per-address exponents from smallest upward.

Indeed F is a union-capacity function of fixed banks and is submodular. At the minimizing θ, unions of tied subsets remain minimizers (apply submodularity, and minimality also to the intersection when it is nonempty). The first maximum common rate is θ by the Hall criterion, and any solution achieving it must put exactly that rate on every address of the tied cut: their total uses all F(J_*) capacity. In any such solution those classes saturate all of their incident banks. Deleting these banks leaves precisely the marginal function F(S∪J)−F(S), and the same argument recurses. No next rate equals or falls below θ, because a further cut attaining θ or less would have made the earlier union bigger or lowered the previous minimum. This also proves feasibility of the resulting vector by separately filling each block against its remaining banks.

## Reading it by exact min cuts

In any remaining network, for a candidate common rate t make source-to-class capacities t m_i, class-to-incident-bank edges effectively infinite, and bank-to-sink capacities equal to their supplies. Minimum cut is
    min_J [t·m(remaining\J) + F(S∪J)−F(S)].
Thus the demand is feasible iff the cut saturates the whole source supply. At the exact threshold take the largest source side among the minimum cuts, then discard the classes and their banks. All possible critical rates are ratios a/(D b) with integer 0≤a≤D, 1≤b≤total multiplicity. Distinct such rationals are separated by at least 1/(D·total multiplicity²), so rational bisection and an exact final min cut suffice. Dual banks with identical hit sets may be merged before computing any flow. This construction applies even when the shortest cut is very far from the full projective bank.

## A three-tier Fano slice

Use the nonzero binary vector representatives in order of integer masks 1,…,7, and choose indices [3,6,2,0,4] zero-based, with weights [6,17,5,44,1]. The three successive blocks use 4, 2 and 2 supply units out of eight. Their demands are 44,17,12. Thus the exponent profile has tiers 5/88, 5/68, and 5/48. The diagonal exponent sees only 5/88, whereas the full allocation gives the other addresses strictly higher growth without reducing it.

## Exact replay

An exhaustive ratio calculation and independent integer max flow check feasibility and the strictly increasing levels on 80 generated projective boards.

```js
const mod=(a,p)=>(a%p+p)%p;
function geom(l,r){
 const pow=l**r,V=[];
 for(let k=1;k<pow;k++){let x=k,a=[];for(let i=0;i<r;i++){a.push(x%l);x=Math.floor(x/l)}
 if(a.find(v=>v!==0)===1)V.push(a);}
 return {V,pow};
}
function profile(l,r,ids,W){
 const {V,pow}=geom(l,r),I=ids.map(i=>V[i]);
 const cap=k=>k===0?0:pow-V.filter(f=>I.every((v,i)=>!(k>>i&1)||mod(v.reduce((s,w,j)=>s+w*f[j],0),l)!==0)).length;
 const n=ids.length,g=(1<<n)-1,m=k=>W.reduce((s,w,i)=>s+((k>>i&1)?w:0),0);
 let S=0,ans=[];
 while(S!==g){
  const R=g^S;let a=Infinity,b=1,J=0;
  for(let k=R;k;k=(k-1)&R){let x=cap(S|k)-cap(S),y=m(k);
   if(x*b<a*y){a=x;b=y;J=k}
   else if(x*b===a*y)J|=k;
  }
  ans.push([J,a,b,m(J),cap(S|J)-cap(S)]);S|=J;
 }
 return ans;
}
let seed=7,next=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n};
function send(l,r,ids,W,P){
 const {V,pow}=geom(l,r),n=ids.length,D=P.reduce((z,x)=>z*BigInt(x[3]),1n),F=1+n+V.length,s=0,t=F+1;
 const E=Array.from({length:t+1},()=>Array(t+1).fill(0n)),inf=BigInt(pow)*D+1n;
 for(let i=0;i<n;i++){
  const [J,,,w,a]=P.find(x=>x[0]>>i&1);
  E[s][1+i]=BigInt(W[i])*BigInt(a)*D/BigInt(w);
  E[1+i][F]=inf;
  for(let j=0;j<V.length;j++)if(mod(V[ids[i]].reduce((u,x,k)=>u+x*V[j][k],0),l)===0)E[1+i][1+n+j]=inf;
 }
 E[F][t]=BigInt(pow-V.length)*D;
 for(let j=0;j<V.length;j++)E[1+n+j][t]=D;
 let flow=0n;while(true){
  let old=Array(t+1).fill(-1),q=[s];old[s]=s;
  for(let i=0;i<q.length;i++)for(let j=0;j<=t;j++)if(old[j]===-1&&E[q[i]][j]>0n){q.push(j);old[j]=q[i]}
  if(old[t]===-1)break;
  let f=inf;for(let j=t;j!==s;j=old[j])if(E[old[j]][j]<f)f=E[old[j]][j];
  for(let j=t;j!==s;j=old[j]){E[old[j]][j]-=f;E[j][old[j]]+=f}flow+=f;
 }
 return flow===BigInt(pow)*D;
}
let checks=0;for(const [p,r] of [[2,3],[3,2],[3,3],[5,2]])for(let k=0;k<20;k++){
 let all=geom(p,r).V.map((_,i)=>i);for(let i=all.length-1;i>0;i--){let j=next(i+1);[all[i],all[j]]=[all[j],all[i]]}
 const ids=all.slice(0,Math.min(all.length,8)),W=ids.map(()=>1+next(30)),P=profile(p,r,ids,W);
 if(!send(p,r,ids,W,P))throw [p,r,ids,W,P];
 if(P.some((x,i)=>i>0&&x[4]*P[i-1][3]<=P[i-1][4]*x[3]))throw P;
 checks++;
}
const demo=profile(2,3,[3,6,2,0,4],[6,17,5,44,1]);
console.log({checks,demo});
```
