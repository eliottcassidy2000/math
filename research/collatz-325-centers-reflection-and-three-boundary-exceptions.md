# The 86 optimal bonus centers almost reflect between rails

The [325-center bound](https://github.com/eliottcassidy2000/math/blob/e2774493139cba2b0779dc82f902864239f55c9b/research/collatz-optimal-distance-192-bank-exact-325-new-centers.md) lists 86 mandatory bonus centers on each rail. **83 are exact reflected pairs with equal price.** The remaining three on each side are a discrete endpoint correction, not another graph of unknown coincidences.

Use the normalized coordinate (c=(P-\theta M)/\theta) with (\theta=j a_i/b_i). The support at that phase is the membership in
```
[d_i/a_i, (d_i+12 b_i)/a_i),
```
over all integral wrap indices at the phase. The minus offsets send this interval to its reflection under c↦12−c, up to exchanging closed and open endpoints. Write a reduced center as P/n = b/k with n=242θ. Its reduced label is (k, w=242b−Mk), so c=w/k. The reflection becomes (k,w)↦(k,12k−w), preserving the reduced lattice. This turns the full two-rail census into a one-rail comparison plus checks of the strip endpoints. Keep the forced mask-584 centers out before comparing the bonus list.

Only these plus labels fail to have a reflected bonus on minus: (224,1462) at price 8; (572,3366) at price 10; (88,946) at price 14. The unmatched minus labels are (224,258) at price 8; (572,594) at price 10; (264,1298) at price 12. The common 83 have equal prices, so total bonus stock differs by exactly two, as the original certificate reports. An open-interval parity comparison would erase precisely the information responsible for these exceptions.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const weights=[[1,12],[2,4],[4,9],[8,8],[16,5],[32,14],[64,7],[128,14],[146,7],[256,8],[383,3],[512,11],[520,2],[778,2],[779,5],[783,1],[957,1]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inactive=new Set([4,16,18,32,64]);
const cost=a=>prices.get(a)??0;
if(weights.reduce((t,[v,w])=>t+w,0)!==113||
   A.some(a=>weights.reduce((t,[v,w])=>t+w*dot(a,v),0)>22+4*Number(a===584)+cost(a)))
 throw Error("cut certificate");
if(X.reduce((t,x)=>t+x,0)!==888||
   Math.min(...Array.from({length:1023},(_,i)=>A.reduce((t,a,j)=>t+X[j]*dot(a,i+1),0)))!==192)
 throw Error("code distance");
const pair=(a,b)=>{const g=gcd(a,b);return [b/g,a/g];};
const out=[];
for(let neg=0;neg<2;neg++){
 const M=neg?1536*242*2000-373421865-12:373421865;
 const m=Z.map(([a,b,d])=>(a*M+(neg?12*(a-b)-d:d))/b), stable=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++)for(let P=j*m[i];P<j*(m[i]+12)&&P<31*M;P++){
  const n=j*Z[i][0]*242/Z[i][1],old=stable.get(P)??[0,n];
  if(old[1]!==n)throw Error("crossed slope");
  old[0]|=1<<i;stable.set(P,old);
 }
 const anchor=new Set([...stable].filter(([P,[a]])=>a===584).map(([P])=>P));
 const C=new Map();
 for(const [P,[a,n]] of stable){
   if(anchor.has(P*4752/n))continue;
   const [k,b]=pair(P,n),key=[k,242*b-M*k].join();
   C.set(key,(C.get(key)??0)+cost(a));
 }
 out.push(new Map([...C].filter(([a,w])=>w>4)));
}
const ref=([k,b])=>[k,12*k-b].join();
const O=out.map((P,i)=>[...P].filter(([x])=>!out[1-i].has(ref(x.split(",").map(Number)))));
if(out.some(P=>P.size!==86)||O.some(P=>P.length!==3))throw Error("inventory");
for(const [x,w] of out[0])if(out[1].has(ref(x.split(",").map(Number)))&&out[1].get(ref(x.split(",").map(Number)))!==w)throw Error("price");
if(JSON.stringify(O.map(L=>L.sort()))!==JSON.stringify([[["224,1462",8],["572,3366",10],["88,946",14]],[["224,258",8],["264,1298",12],["572,594",10]]]))throw Error(JSON.stringify(O));

```
