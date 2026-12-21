# Two Boolean magnitude marks are optimal at the sharp two-million edge

The [2,097,152-append exact certificate](https://github.com/eliottcassidy2000/math/blob/d4d28d7b4b3b328816e42438ae7f6c488216d8f5/research/weil-gilbreath-two-million-right-edges-sharp-161-170.md) first requires width 170 at the edge ending at **20,831,761**. The exact mass demand is 878 including the leader 1, from depth 151; the next gap is only 21 in half-gap units. In the [coupled min-plus model](https://github.com/eliottcassidy2000/math/blob/d5aeb1619965db3ea0e3550af0a3920fee577cf1/research/shannon-gilbreath-minplus-coarse-right-edge-one-bit.md), old right-edge parities, the finite two-million empirical row caps, the actual incoming half-gap 16 and the following half-gap bound 21 suffice with precisely two extra **single-driver Boolean marks**:

* d[151] equals 6.
* d[156] is at most 3 (it is odd, so this leaves both 1 and 3 available).

The resulting minimum possible new prefix mass is 113, and all reachable overload margins are nonnegative, with the minimum zero. The mass can be far smaller than the old exact demand because each candidate driver is priced against its compatible suffix, not against the demand of the observed tape. No single exact old driver suffices even if one is allowed to choose its position freely. Therefore no single Boolean function of one old driver suffices either. This lower bound does not cover arbitrary joint Boolean functions of several drivers. The exact safe grid, when only the two named heights are fixed, consists of (4,3), (6,1), (6,3), (8,3), (12,3).

The verifier propagates reachable heights forward and minimum compatible mass backward; an admissible transition from y to z requires old driver y+z or nonnegative y−z. Parities of all new states follow from the recurrence and are not independently fitted. A new height y>1 overloads precisely if its minimum achievable suffix strictly after it is below y−1. After depth 160 the supplied cap is binary. The numerical inputs below come from the referenced prime sieve/replay with width 170: take per-depth maxima and save the edge immediately before appending 20,831,761. This is a certificate under a finite empirical cap profile, not a proof of renewal or of the corresponding caps from partial raw data.

```js
const cap=[105,93,90,90,88,88,86,85,78,78,77,76,74,74,72,71,66,66,66,66,66,65,64,64,63,63,62,61,60,60,59,59,56,56,56,55,54,54,53,53,52,52,52,52,52,52,52,52,51,51,50,50,48,48,48,47,47,47,47,46,46,46,45,45,45,45,45,45,44,44,44,43,43,43,42,41,41,41,41,41,40,40,40,40,40,40,40,40,40,39,39,39,39,39,39,39,36,36,36,36,35,35,34,33,29,29,28,28,27,27,27,27,26,25,25,25,25,25,25,25,22,22,22,21,21,21,20,20,19,19,19,18,18,18,17,17,16,15,15,15,15,15,14,14,14,14,14,14,13,13,12,12,7,7,6,5,5,5,4,4,2,1,1,1,1,1,1,1,1,1];
const old=[5,4,2,22,1,5,1,8,1,2,55,47,16,14,6,4,8,7,50,49,5,4,48,48,4,4,4,4,1,1,2,2,0,1,53,52,2,2,51,50,1,0,0,1,0,1,1,0,1,0,50,49,0,0,48,47,2,1,1,1,1,0,1,0,0,1,42,41,2,2,40,40,2,2,1,1,0,1,0,1,0,0,36,35,1,0,34,33,1,0,3,3,0,0,3,3,0,0,36,36,0,1,32,31,1,1,3,3,0,0,2,2,0,0,25,24,1,0,23,22,1,0,0,1,1,0,0,1,0,0,17,17,0,1,14,14,0,0,2,1,0,1,1,0,0,1,7,6,1,0,7,6,0,1,1,0,1,1,0,1,1,0,1,1,0,0,0,0,1,1];
const x=16,xnext=21,n=170;
const chars=[x&1];for(let i=0;i<n-1;i++)chars.push(chars[i]^(old[i]&1));
const edge=(kn=new Map(),ky=new Map())=>{const allow=(i,y,z)=>{let a=y+z,b=y-z;if(kn.has(i))return kn.get(i).has(a)||(b>=0&&kn.get(i).has(b));return a<=cap[i]||(b>=0&&b<=cap[i]);};const Ys=cap.map((v,i)=>i===0?[x]:ky.has(i)?[...ky.get(i)]:Array.from({length:Math.floor((v-chars[i])/2)+1},(_,j)=>chars[i]+2*j));const F=Ys.map(a=>a.map(()=>0)),T=Ys.map(a=>a.map(()=>1e7));F[0][0]=1;
for(let i=0;i+1<n;i++)for(let j=0;j<Ys[i].length;j++)if(F[i][j])for(let k=0;k<Ys[i+1].length;k++)if(allow(i,Ys[i][j],Ys[i+1][k]))F[i+1][k]=1;
let bad=[], margin=Infinity;T[n-1]=Ys[n-1].slice();for(let i=n-2;i>=0;i--)for(let j=0;j<Ys[i].length;j++)if(F[i][j]){const y=Ys[i][j];let best=1e7;for(let k=0;k<Ys[i+1].length;k++)if(allow(i,y,Ys[i+1][k]))best=Math.min(best,T[i+1][k]);T[i][j]=y+best;if(best>=1e7)continue;if(y>1){margin=Math.min(margin,best-y+1);if(best<y-1)bad.push([i,y,best]);}}
return {ok:!bad.length&&T[0][0]>=xnext-1&&T[0][0]<1e7,n:bad.length,bad:bad.slice(0,20),margin,mass:T[0][0]};};
const read=(i,values)=>[i,new Set(values)];
const proof=edge(new Map([read(151,[6]),read(156,[1,3])]));
if(!proof.ok||proof.mass!==113||proof.margin!==0||edge().ok)throw Error("two-mark result");
for(let i=0;i<n;i++)if(edge(new Map([read(i,[old[i]])])).ok)throw Error("single named value works");
const safe=[];
for(let a=0;a<=12;a+=2)for(let b=1;b<=5;b+=2)
 if(edge(new Map([read(151,[a]),read(156,[b])])).ok)safe.push([a,b]);
if(JSON.stringify(safe)!=="[[4,3],[6,1],[6,3],[8,3],[12,3]]")throw Error("named table");
```
