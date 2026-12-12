# An 18-layer consecutive switch for one five-player game

[Riemann's 22-swap isolator](riemann_jeffries_dice_five_player_22_switch_moment_cube_20261212.md) keeps the spectators above the edited pair. Following [the two- and six-swap construction](lagrange_jeffries_hypertournament_spectator_switch_six_20261212.md), let the spectators share an arbitrary moving pattern. Then **18 consecutive adjacent swaps** transfer one win in one five-player game and preserve every other win count through arity five. In the model with all edited indices consecutive and at least three spectators following the same pattern, 18 is the exact minimum. With gaps allowed, 18 is an upper bound, not a claimed minimum.

## A small moment system and a witness

Swapping a fixed pair at layer h transfers ε times the product of the smaller-face counts of the other players in the contest, where each smaller-face count is h or h+1. Use three distinct target columns a,b,c and a common spectator column g. For a polynomial P in these columns, let D(P) be its signed sum over the edited layers.

When there are at least three spectators using g, the exact equations are D(g^j)=0 for j=0,1,2,3; D(xg^j)=0 for a target x and j=0,1,2; D(xyg^j)=0 for distinct targets x,y and j=0,1; and D(abc)=1. The table in the first replay satisfies precisely these equations. It uses equal spectator counts on each consecutive pair of layers and opposite signs within each pair. All equations persist after a common translation. Hence the template packs into 18 interleaved balanced progressions, by the argument in the previous note (reverse the field ordering for residues in which the spectators precede the target fiber). This sharpens the swap budget in the broader local model, while leaving the face-count exponent and the arbitrary-gap optimum open.

## An analytic small-budget obstruction

In general let k be the number of extra target players and also suppose there are k spectators with the same column g. An isolator cannot use at most 2k swaps, even with gaps. An empty read forces an equal number m of positive and negative layers. If m≤k, the two multisets of g values have the same first m power sums and hence are identical by Newton's identities. As g_l is h_l or h_l+1 at distinct integer h_l, each such value occurs exactly twice and is achieved on consecutive layers with opposite signs. For any target x, the equations D((x−g)g^j)=0 for j=0,…,m−1 give a Vandermonde system on these m distinct g values. Each signed pair deviation must therefore vanish. But at the earlier layer x−g≤0, and at the later layer x−g≥0, so both deviations must vanish separately. All targets equal g, contradicting the unit transfer.

## Exhaustion for consecutive edits

For 8, 10, 12, 14, 16 layers, translate to start at zero. Fix first sign positive, since reversing all signs exchanges +1 and −1. For each balanced sign pattern, enumerate the g columns satisfying its three pure moments, then enumerate target columns satisfying the one-target equations. Join two such columns if their pair equations hold. Count triangles and test their cubic read. No target can equal g, and a repeated target column cannot produce an odd answer: x²y≡xy mod 2 and the pair read is zero. Thus the three target columns can be taken distinct. In increasing lengths the numbers of eligible spectator/sign combinations are 8, 16, 49, 210, 1019; the numbers of triangles tested are 0, 0, 18, 146, 3816. None had cubic read ±1. This excludes every consecutive budget below 18 in this specified model (the analytic obstruction excludes ≤6). Odd budgets cannot balance the pair.

## Exact replay

The witness check uses 1,488 subset/translation reads. Signs in the stored table are reversed at readout to give the desired positive transfer.

```js
const w={"h":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17],"s":[1,-1,-1,1,1,-1,1,-1,-1,1,1,-1,-1,1,-1,1,1,-1],"g":[1,1,3,3,5,5,7,7,9,9,11,11,13,13,15,15,17,17],"a":[0,1,2,4,4,5,7,7,9,10,10,12,12,13,15,15,17,17],"b":[1,1,2,3,4,5,6,7,8,9,10,11,12,13,15,16,17,18],"c":[1,1,3,3,5,5,7,7,8,9,10,12,13,13,14,16,17,18],"d":-1};
const V=[w.a,w.b,w.c,...Array(5).fill(w.g)];
let checks=0;
for(let k=0;k<16;k++){
 const h=w.h.map(x=>x+k), X=V.map(v=>v.map(x=>x+k));
 if(!X.every(v=>v.every((x,i)=>x===h[i]||x===h[i]+1)))throw Error("invalid smaller-face count");
 for(let m=0;m<1<<X.length;m++){
  const I=X.filter((_,i)=>m>>i&1);
  if(I.length>3)continue;
  const d=h.reduce((s,_,i)=>s-w.s[i]*I.reduce((a,x)=>a*x[i],1),0);
  if(d!==+(m===7))throw Error([m,k,d]);
  checks++;
 }
}
console.log({checks});
```

The finite exclusion code (ordinary safe-integer arithmetic at these sizes):

```js
function go(m){
 const N=1<<m,h=Array.from({length:m},(_,i)=>i), pop=new Uint8Array(N), id=new Uint8Array(N);
 for(let a=1;a<N;a++){pop[a]=1+pop[a&(a-1)];id[a]=31-Math.clz32(a&-a);}
 const v=Array.from({length:N},(_,a)=>h.map(i=>i+(a>>i&1)));
 let trials=0,gcount=0,signs=0;
 for(let p=1;p<N;p+=2)if(pop[p]===m/2){
  signs++;const s=h.map(i=>(p>>i&1)?1:-1);
  const D=(...z)=>s.reduce((a,e,i)=>a+e*z.reduce((p,u)=>p*u[i],1),0);
  const f=h.map(i=>s[i]*(2*i+1)),e=h.map(i=>s[i]*(3*i*i+3*i+1));
  const t1=D(h),t2=D(h,h),t3=D(h,h,h);
  const a=new Int8Array(N),b=new Int16Array(N),c=new Int16Array(N),gList=[],L=[];
  for(let j=0;j<N;j++){
   if(j){let i=id[j],k=j&(j-1);a[j]=a[k]+s[i];b[j]=b[k]+f[i];c[j]=c[k]+e[i];}
   if(a[j]+t1===0){L.push(j);if(b[j]+t2===0&&c[j]+t3===0)gList.push(j);}
  }
  for(const g of gList){
   gcount++;
   const A=L.filter(x=>x!==g&&!D(v[x],v[g])&&!D(v[x],v[g],v[g]));
   const M=A.map(()=>[]);
   for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(!D(v[A[i]],v[A[j]])&&!D(v[A[i]],v[A[j]],v[g]))M[i].push(j);
   for(let i=0;i<A.length;i++)for(const j of M[i])for(const k of M[j])if(M[i].includes(k)){
    trials++;
    const d=D(v[A[i]],v[A[j]],v[A[k]]);
    if(Math.abs(d)===1)return {solution:{h,s,g:v[g],a:v[A[i]],b:v[A[j]],c:v[A[k]],d},signs,trials,gcount};
   }
  }
 }
 return {signs,trials,gcount};
}
for(const n of [8,10,12,14,16]){
 const r=go(n);
 if(r.solution)throw Error("unexpected witness");
 console.log(n,r);
}
```
