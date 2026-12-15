# Centering the reserved trades reduces the universal reset overhead to O(1)

The [shared binary reset](https://github.com/eliottcassidy2000/math/blob/0f6160169be20e0f9431cac24932d5cd11b6290b/research/gilbreath-wheel-reset-sharp-leading-square-root-length.md) gives 2√D+O(log D). By putting each reserved square-sum trade near the **middle of the same interval**, one obtains the stronger leading-scale law
```
L_min(D) = 2√D + O(1)
```
for the shortest universal length, all odd D. In fact ceil(2√D)+21 suffices for all sufficiently large D. The exact compiler here uses 247 steps at D=10005 and 2015 at D=1000001. The proof preserves the arbitrary entrance phase and all endpoints. It does not bound the number of composite intermediate labels.

## What a reserved position really costs

For the available ordered clock positions U, the span of sums of floor(|U|/2) selected positions equals Σ_(x∈U)|x−c_U|, where c_U is any median. For the full interval of L positions this is floor(L²/4). Let c be its midpoint and R the removed positions (trades and a filler run). Removing |R| positions moves the median by at most |R|+1. Hence the surviving span is at least
```
floor(L²/4) − Σ_(x∈R)|x−c| − |R|(|R|+1).
```
The loss depends on total distance from the center, not L times the number of reservations.

Center each four-position trade of span A first, then translate by the smallest nonnegative amount that avoids previous reservations, at most O(log D) positions. The available margin is Ω(√D): after splitting the largest binary place, all spans are ≤(5/(2√2))√D. The total distance of its four positions from the midpoint is at most 2A+O(log D). The sum of the spans is at most
```
(5/2)·[1/(1−1/√2)+2]·√(D/2),
```
using the geometric sum over binary powers through the second-highest bit, plus two copies of the split largest trade. The special six-position weight-two trade has constant span. Twice the displayed bound is less than 20√D. There are O(log D) relocated sites, so all translation overhead contributes O(log²D) to the moment.

For the filler, start at the midpoint and search right for a clean run of g=O(√log D) positions. With O(log D) reserved sites the search stops within O((log D)^(3/2)), so the removed moment from that run is also O(log²D). Thus the total loss from the full interval is at most 20√D+o(√D). At L=ceil(2√D)+21 the surviving fixed-size-sum span is at least D−1 for all sufficiently large D.

## Filling the gaps and finishing the same word

Use the verified shared-block construction: the chosen filler gives an uninterrupted sum interval wider than every one-step gap along a monotone fixed-size subset path in the other free positions. It therefore fills every missing first sum. Each reserved binary trade keeps that sum unchanged, so it can then correct the square sum independently without revising any fixed positions. The [centered endpoint lower bound](https://github.com/eliottcassidy2000/math/blob/c6b69cf6fc2494981711435c16f520fee4f372ce/research/gilbreath-wheel-reset-missing-end-bands-and-255-285.md) implies the matching 2√D lower scale. The exact additive constant remains open.

The replay picks the first length that works for this compiler, which need not be globally optimal, and checks 52,884 small phase/endpoint cases.

```js
const md=(a,D)=>(a%D+D)%D;
function layout(D){
 const k=Math.ceil(Math.log2(D)),t=6+4*(k<3?k-1:k),g=2*Math.ceil(Math.sqrt(t+5))+4;
 const spec=k<3?Array.from({length:k-1},(_,i)=>[i+1,i+1]):[...Array.from({length:k-2},(_,i)=>[i+1,i+1]),[k-1,k-2],[k-1,k-2]];
 for(let L=Math.ceil(2*Math.sqrt(D-1));;L++){
  const z0=Math.floor((L-8)/2);if(z0<0)continue;
  const tr=[[[z0,z0+4,z0+6],[z0+1,z0+2,z0+7]]],seen=new Set(tr[0].flat()),ids=[0];
  let bad=false;
  for(const [id,i] of spec){const s=2**(Math.floor(i/2)-(i%2===0?1:0)),t=2**i/s;let z=Math.floor((L-1-s-t)/2);
   if(z<0){bad=true;break;}
   while([z,z+s,z+t,z+s+t].some(a=>seen.has(a)))z++;
   if(z+s+t>=L){bad=true;break;}
   const lo=[z+s,z+t],hi=[z,z+s+t];tr.push([lo,hi]);ids.push(id);
   for(const a of [...lo,...hi])seen.add(a);
  }
  if(bad)continue;
  let start=-1,z1=Math.max(0,Math.floor((L-g)/2));
  for(let i=z1;i+g<=L;i++)if(Array.from({length:g},(_,j)=>i+j).every(x=>!seen.has(x))){start=i;break;}
  if(start<0)continue;
  const U=Array.from({length:L},(_,i)=>i).filter(i=>!seen.has(i)&&(i<start||i>=start+g)),n=U.length>>1;
  let width=0;for(let i=0;i<n;i++)width+=U[U.length-1-i]-U[i];
  if(width<D-1)continue;
  return {L,tr,g,start,U,ids};
 }
}
function reset(D,P,s,a,b){
 const {tr,start,g,U,ids}=P,k=U.length>>1,h=g>>1,idx=Array.from({length:k},(_,i)=>i);
 const base=tr.flatMap(z=>z[0]), T0=base.reduce((r,x)=>r+x+1+s,0);
 const F0=h*(start+1+s)+h*(h-1)/2;
 let sum=idx.reduce((r,i)=>r+U[i]+1+s,0);
 const target=sum+md(a-T0-F0-sum,D);
 let delta=target-sum;
 while(delta>h*(g-h)){
  let i=k-1;while(i>=0&&idx[i]===(i===k-1?U.length-1:idx[i+1]-1))i--;
  if(i<0)throw Error("path");
  let step=U[idx[i]+1]-U[idx[i]];idx[i]++;delta-=step;
 }
 if(delta<0)throw Error("gap");
 const F=Array.from({length:h},(_,i)=>start+i);
 for(let i=h-1;i>=0;i--){const t=Math.min(delta,g-h);F[i]+=t;delta-=t;}
 const A=idx.map(i=>U[i]).concat(F),S=A.concat(base).reduce((r,x)=>r+(x+1+s)**2,0);
 const bits=md((b-S)*((D+1)/2),D);
 const Z=A.concat(tr.flatMap((t,i)=>t[Math.floor(bits/2**ids[i])%2]));
 if(new Set(Z).size!==Z.length||md(Z.reduce((r,x)=>r+x+1+s,0)-a,D)||md(Z.reduce((r,x)=>r+(x+1+s)**2,0)-b,D))throw Error("target");
}
let tests=0;
for(const D of [3,5,7,9,11,17,25,31]){const P=layout(D);for(let s=0;s<D;s++)for(let a=0;a<D;a++)for(let b=0;b<D;b++){reset(D,P,s,a,b);tests++;}}
console.log({tests,L:[101,10005,1000001].map(D=>[D,layout(D).L])});
```
