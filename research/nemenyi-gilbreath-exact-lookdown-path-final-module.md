# Exact shortest-path optimization of the final cap-two module

Keep the first six modules of [Euclid's variable-cap certificate](./euclid-gilbreath-cap-two-leading-seam-wheel-certificate.md), including the shared deductions. They cost 9,577 marked height bits and 117,877 prime-cap jumps outside the final module. Following [Weil's variable-lookdown proposal](./weil-gilbreath-variable-lookdowns-in-last-cap-two-seam.md), allow every integer lookdown from 170 to 300 at each of the sixteen odd caps in the final module of 12,470 normalized half-gaps, starting with certified cap 34 at row 5 after the wheel drop.

The exact optimum within this menu includes the following choices:

| final exact head, gaps | final height bits | total height bits | total cap-chain jumps |
|---:|---:|---:|---:|
| 3,876 | 711 | 10,288 | 119,375 |
| 3,935 | 697 | 10,274 | 119,367 |
| 3,969 | 690 | 10,267 | 119,361 |

The 3,969-gap choice uses the same witness count as Euclid's 3,971-gap schedule, with 21 fewer height bits. For the identical 3,935-gap head and cap chain in Weil's comparison, there are 13 fewer height bits. In terms of height bits versus head size alone, the menu yields 429 nondominated pairs, from a 2,923-gap head to the 4,995-gap option; the full checked frontier is returned by the replay below. The prime-cap workload is a separate coordinate, not folded into the bit minimum.

## State and exactness

The state is (current cap, current source depth). The parity row is determined by the supplied top tape and the depth. On even caps take the longest zero run, as in the original verifier. On each odd cap, for a selected K the required target intervals are the [j,j+K] whose ending target parity is odd. The only possible obstruction on those targets is equality with the odd cap. One strict source somewhere in each interval excludes equality. Greedy chooses the rightmost valid source in the first uncovered interval and gives the minimum number of positive marks for that transition. These sites are read once each, and different stages use different source depths. Once two partial paths reach the same state, all future transitions have identical candidates and costs; keeping only the cheaper path is therefore exact. At terminal cap two set H=r+z where z is the first odd entry determined from parity. At that seam every later leading cone contains the same strict seed. For the three displayed schedules the original leading wall is checked by direct integer folding of the exact head, reaching binary depth 51 in each case.

The complete run ends at 2,085 distinct depth states. For H≤3969 the least final height cost is 690; for H≤3935 it is 697; with cost≤711 the earliest head is 3876. Those are only optimal within the stated menu, fixed earlier modules, forced even-depth choices, and strict-shelter verifier. The whole known top parity tape and indexed prime-cap witnesses remain inputs. The generation check at row 146 allows the program to *locate* candidate strict marks, but the certificate verifies each selected mark rather than assuming that row. No open prime statement is claimed.

## Reproduction (JavaScript function body)

```js
const n=12470, M=200000, s=new Uint8Array(M),p=[];
for(let q=3;q*q<M;q+=2)if(!s[q])for(let x=q*q;x<M;x+=2*q)s[x]=1;
for(let q=3;q<M;q+=2)if(!s[q])p.push(q);
let v=Uint8Array.from({length:n},(_,i)=>(p[i+1]-p[i])/2);
const words=[],early=[],runs=[];
for(let r=0;r<=6500;r++){
 let b=new Uint32Array(Math.ceil(v.length/32)),z=0,t=0;
 for(let j=0;j<v.length;j++){if(v[j]&1){b[j>>>5]|=1<<(j&31);z=Math.max(z,t);t=0;}else t++;}
 runs[r]=Math.max(z,t);words.push(b);if(r<146)early.push(v);
 else if(r===146&&!v.every(x=>x<=1))throw Error("base binary for witness generation");
 let w=new Uint8Array(v.length-1);
 for(let j=0;j<w.length;j++)w[j]=r<146?Math.abs(v[j+1]-v[j]):v[j+1]^v[j];v=w;
}
function next(b,j,end){if(j>=end)return end;let k=j>>>5,w=b[k]&(-1<<(j&31));while(!w&&++k<b.length)w=b[k];return w?Math.min(end,(k<<5)+31-Math.clz32(w&-w)):end;}
function prev(b,j){let k=j>>>5,w=b[k]&(-1>>>(31-(j&31)));while(!w&&--k>=0)w=b[k];return w?(k<<5)+31-Math.clz32(w):-1;}
function marks(C,r,K){
 const q=r+K,L=n-q;
 let mb=0,j=next(words[q],0,L);
 while(j<L){
  let z=j+K;
  if(r>=146)z=prev(words[r],z);
  else {const a=early[r];while(z>=j&&!(a[z]>0&&a[z]<C))z--;}
  if(z<j)return Infinity;
  mb++;j=next(words[q],z+1,L);
 }
 return mb;
}
function opt(lo,hi){
 let layer=new Map([[5+runs[5],{m:0,back:null}]]);
 for(let cap=33;cap>=3;cap-=2){
  const newLayer=new Map;
  for(const [r,x] of layer)for(let k=lo;k<=hi;k++){
   let q=r+k;
   if(cap>3)q+=runs[q];
   const m=x.m+marks(cap,r,k),o=newLayer.get(q);
   if(Number.isFinite(m)&&(!o||m<o.m))newLayer.set(q,{m,back:x,r,k});
  }
  layer=newLayer;
 }
 let endpoints=[];
 for(const [r,x] of layer){
  const z=next(words[r],0,n-r); if(z===n-r)continue;
  endpoints.push({r,z,H:r+z,m:x.m,x});
 }
 endpoints.sort((a,b)=>a.H-b.H||a.m-b.m);
 const pareto=[];let least=Infinity;
 for(let y of endpoints)if(y.m<least){
  least=y.m;let a=[],x=y.x;while(x.back){a.push(x.k);x=x.back;}
  let i=y.H,J=0;while(i<n){let j=i+1;while(j<n&&p[j+1]-p[i]<=72)j++;if(p[j]-p[i]>72)throw Error("gap");i=j;J++;}
  pareto.push({r:y.r,z:y.z,H:y.H,m:y.m,ks:a.reverse(),J,prime:p[y.H]});
 }
 return {size:layer.size,pareto};
}
return opt(170,300);
```
