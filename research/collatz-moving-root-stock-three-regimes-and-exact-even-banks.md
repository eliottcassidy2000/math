# Three stock regimes on the unchanged moving-root incidence board

For the stabilized 30-wrap board with all integer strip products factorable by a shared CRT root, the minimum length at **every even distance 192≤d≤540** is
```
max(5d−72, 6d−504, 7d−972).
```
The last branch is exact at **every integer distance 468≤d≤540**, including odd ones. Its first possible equality is therefore exactly **468**. This gives the intermediate stock regime below [the independently proved 2,808-cell ceiling at d=540](https://github.com/eliottcassidy2000/math/blob/0f36a5253864ff0249f8c1aab5916eaa99320d65/research/collatz-moving-root-distance-540-sharp-length-2808.md). It agrees with [Hardy's upper integer range](https://github.com/eliottcassidy2000/math/blob/d8006a261956b0865cf3e9b3dd3b0da1f9ee19fa/research/collatz-thirty-wrap-exact-high-distance-cell-counts.md). No exact claim is made here for odd distances below 468. These are fixed-stock absolute incidence codes, not raw comparisons between tables and not widened-gap constructions.

## Lower bounds as finite stock charges

Let n_a be the chosen number of copies of physical mask a, not exceeding its integer strip stock s_a. Let D_v be the distance at input difference v. For any weights w_v≥0 put C(a)=Σ_v w_v·par(v & a). Then
```
n ≥ d Σ_v w_v − Σ_a s_a max(0, C(a)−1).
```
Indeed Σ_a C(a)n_a=Σ_v w_v D_v≥d Σ_v w_v, and use the individual stock bounds for C(a)>1. We use the existing [5d−72 surcharge](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md). The new middle certificate puts weight 1/2 on the ten singleton differences and on difference 895, except at singleton 128, which has weight 1. Its total weight is six, and the five excess-stock masks are 144,584,530,208,386, with stocks 108,72,84,108,132. Hence the cost 6d−504. For the upper certificate add a half-weight on singleton 512 to the nine-cut certificate obtained after pinning its stock at the ceiling. Now the cost is 7d−972. The crossings are 432 and 468. In particular no bank at d<468 can attain 7d−972, since the middle bound is strictly stronger there.

## Exact attainable banks, no optimizer required during replay

The data encode 27 even endpoints; on each segment use the affine interpolation of their count vectors. The replay checks integrality, all stocks, and every input difference. Above 468 the only fractional entries at odd d can be rounded up/down among six coordinates while keeping n and all distances. The replay enumerates those at each d. The originally used numerical optimization is not needed to verify any claim.

Products are selected from the exact stabilized stock on each rail. Once the requested counts are verified, [the common-root CRT lift](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md) simultaneously factors those distinct products in a square of radius at most half the least order. It is not a square-root-sized crop.

```js
const S=[[1,4920],[16,4392],[8,3252],[32,2976],[256,2208],[64,1296],[2,984],[4,648],[128,444],[512,96],[144,108],[520,144],[18,132],[80,144],[768,144],[36,216],[257,132],[10,108],[260,96],[72,60],[584,72],[3,132],[530,84],[96,156],[208,108],[5,132],[9,264],[48,252],[258,60],[386,132]];
const pieces=[[192,[36,0,12,0,0,0,12,0,12,12,36,24,0,12,72,96,0,24,36,24,72,60,12,24,60,60,36,72,0,84]],[216,[36,0,0,36,0,0,0,0,0,36,36,36,0,36,72,108,0,36,36,36,72,72,0,0,72,72,36,72,0,108]],[218,[0,37,2,0,0,0,35,0,0,37,35,37,0,0,72,109,37,37,0,35,72,37,0,37,74,109,35,72,0,109]],[252,[0,54,36,0,0,0,18,0,0,54,18,54,0,0,72,126,54,54,0,18,72,54,0,54,108,126,18,72,0,126]],[264,[0,60,36,0,0,0,12,0,0,60,24,60,0,0,72,132,60,60,0,24,72,60,0,60,108,132,12,72,0,132]],[270,[3,60,39,0,0,0,6,0,3,60,27,63,0,0,72,135,63,63,3,27,72,66,3,63,108,132,6,72,0,132]],[272,[8,32,36,32,0,0,0,0,4,60,28,64,0,28,72,136,60,64,8,32,72,72,4,32,108,128,4,72,0,132]],[276,[6,30,36,36,0,0,0,0,6,60,30,66,0,30,72,138,66,66,6,36,72,72,6,30,108,132,0,72,0,132]],[288,[12,24,24,48,0,0,0,0,12,60,36,72,0,36,72,144,72,72,12,48,72,72,12,24,108,132,0,72,0,132]],[290,[13,23,72,0,0,0,0,0,13,60,37,73,0,37,72,145,73,73,13,0,72,72,13,73,108,132,0,72,0,132]],[302,[19,17,72,0,0,0,0,0,19,60,43,79,0,43,72,151,79,79,19,0,72,72,19,79,108,132,0,72,0,132]],[304,[20,16,12,60,0,0,0,0,20,60,44,80,0,44,72,152,80,80,20,60,72,72,20,20,108,132,0,72,0,132]],[336,[36,0,12,60,0,0,0,0,36,60,60,96,0,60,72,168,96,96,36,60,72,72,36,36,108,132,0,72,0,132]],[360,[48,0,12,48,0,0,0,0,48,60,72,108,0,60,72,180,108,108,48,60,72,72,48,60,108,132,0,72,0,132]],[370,[48,0,17,43,0,0,0,0,53,60,77,113,0,60,72,185,113,108,53,60,72,77,53,70,108,132,0,72,0,132]],[372,[48,0,18,6,0,0,18,18,54,60,78,114,0,42,72,186,132,108,36,60,72,60,54,90,108,132,0,90,0,132]],[396,[48,0,30,18,0,0,6,6,66,60,90,126,0,54,72,198,132,108,60,60,72,84,66,102,108,132,0,78,0,132]],[398,[77,0,2,29,0,0,0,0,67,60,91,127,0,60,72,199,98,108,96,60,72,91,67,98,108,103,29,72,0,132]],[432,[60,0,36,12,0,0,0,0,84,60,108,144,0,60,72,216,132,108,96,60,72,108,84,132,108,120,12,72,0,132]],[444,[48,0,36,24,6,0,0,0,96,66,108,144,12,66,78,216,132,108,96,60,72,108,84,138,108,132,24,66,0,132]],[446,[42,0,64,0,7,0,0,2,98,67,108,144,0,61,79,216,132,98,96,60,72,132,84,145,108,132,8,85,0,132]],[456,[42,0,54,0,12,0,0,12,108,72,108,144,0,66,84,216,132,108,96,60,72,132,84,150,108,132,18,90,0,132]],[458,[54,0,66,0,0,0,0,14,110,60,108,144,2,66,98,216,132,108,96,60,72,132,84,152,108,132,8,90,0,132]],[462,[54,0,66,0,0,0,0,18,114,60,108,144,6,66,102,216,132,108,96,60,72,132,84,156,108,132,12,90,0,132]],[468,[48,0,60,12,0,0,0,24,120,60,108,144,12,72,108,216,132,108,96,60,72,132,84,156,108,132,24,84,0,132]],[504,[48,0,60,84,0,0,0,60,156,60,108,144,48,108,144,216,132,108,96,60,72,132,84,156,108,132,60,48,0,132]],[540,[12,0,24,156,36,0,0,96,192,96,108,144,84,144,144,216,132,108,96,60,72,132,84,156,108,132,132,12,0,132]]];
const X=[48,0,60,12,0,0,0,24,120,60,108,144,12,72,108,216,132,108,96,60,72,132,84,156,108,132,24,84,0,132], Y=[12,0,24,156,36,0,0,96,192,96,108,144,84,144,144,216,132,108,96,60,72,132,84,156,108,132,132,12,0,132];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const m11=[1,2,4,8,16,32,64,128,256,512,895].map(v=>[v,v===128?2:1]);
const m10=[[1,1],[2,1],[4,2],[8,1],[32,2],[64,2],[128,2],[256,1],[512,1],[779,1]];
for(const [W,c,h] of [[m11,6,504],[m10,7,972]]){
 if(W.reduce((t,q)=>t+q[1],0)!==2*c||
  S.reduce((t,[a,b])=>t+b*Math.max(0,W.reduce((l,[v,w])=>l+w*par(v&a),0)-2),0)!==2*h)throw Error("dual");
}
const cuts=Array.from({length:1023},(_,i)=>S.map(([a])=>par((i+1)&a)));
const ok=(c,d)=>c.every((x,i)=>Number.isInteger(x)&&x>=0&&x<=S[i][1])&&
 c.reduce((s,x)=>s+x,0)===Math.max(5*d-72,6*d-504,7*d-972)&&
 cuts.every(C=>C.reduce((s,x,i)=>s+x*c[i],0)>=d);
for(let k=1;k<pieces.length;k++){
 const [u,x]=pieces[k-1],[v,y]=pieces[k];
 for(let d=u;d<=v;d+=2)if(!ok(x.map((a,i)=>a+(y[i]-a)*(d-u)/(v-u)),d))throw Error(["even",d]);
}
for(let d=469;d<=539;d+=2){
 const z=X.map((x,i)=>x+(Y[i]-x)*(d-468)/72), I=z.flatMap((x,i)=>x%1?[i]:[]);
 let yes=false;
 for(let b=0;b<1<<I.length;b++){
  const w=z.map(Math.floor);I.forEach((j,i)=>w[j]+=(b>>i)&1);
  if(ok(w,d)){yes=true;break;}
 }
 if(!yes)throw Error(["odd",d]);
}
```
