# Longer Collatz receipts break the depth-64 whole-class plateau

Extend the [exact through-12 bank](collatz-triple-free-depth-64-two-suffix-smaller-join-motifs.md) on the same 74,130 universally nondescending dyadic seed classes avoiding 111 through depth 64. Use a single reverse receipt for each entire dyadic class, permit meetings only in the supplied forward prefix, and keep the least-positive-lift inequality. Exact counts:

| Maximum reverse length | Classes certified |
|---:|---:|
| 12–14 | 29,411 |
| 15 | 29,425 |
| 16–17 | 29,452 |
| 18 | 29,469 |
| 19 | 29,509 |

Thus the first jump needs length 15, and length 19 certifies 98 additional whole dyadic classes beyond the old plateau. The equality for unions was established previously only for length ≤12; we have not classified unions of partial ternary witnesses at the new budgets.

Example at length 15: the forward seed 532637735901921275 joins the smaller 519479624667351167 at 936119151519238865, after respectively 61 and 15 shortcuts. The rival forward parity word is 111111101001100. The marked last steps are different. The 111s on the *reverse receipt's forward rival* are allowed: the no-111 restriction is on the marked seed orbit only. The whole-class proof uses the same affine index and opposite incoming parity as the source, not extrapolation from the example. The earlier seed history is still at or above its starting height at this landing.

The replay retains integer arithmetic for affine values and lookup keys. The count is about a bounded certificate, not global coverage.

```js
const results=(()=>{
function probe(H,R){
 const Q=[1n],P=[1n];for(let i=1;i<=Math.max(H,R);i++){Q.push(2n*Q.at(-1));P.push(3n*P.at(-1));}
 const maps=Array.from({length:R+1},()=>[new Map(),new Map()]);
 for(let k=1;k<=R;k++)for(let w=0;w<2**k;w++){
  let t=0,c=0n;for(let i=0;i<k;i++)if(w&(1<<i)){t++;c=3n*c+Q[i];}
  if(!t)continue;
  let u=0n,a=1n;for(let i=0;i<k;i++)a=(a&1n)?(a+P[t])/2n:a/2n;
  const r=c*a%P[t];const l=(w>>(k-1))&1,M=maps[t][l];
  if(!M.has(r))M.set(r,[]);M.get(r).push([k,c]);
 }
 function cover(x,u,t,j,e){
  for(let s=1;s<=Math.min(t,R);s++){
   const W=maps[s][1-e].get(u%P[s]);if(!W)continue;
   for(const [k,c] of W){const v=Q[k]*P[t]-Q[j]*P[s];if(v>0n)break;
    const d=Q[k]*u-c;if(d>=P[s]&&d<P[s]*x)return true;}
  }
  return false;
 }
 let A=[{x:0n,u:0n,t:0,run:0,word:0,g:false,b:false}],out=[];
 for(let j=1;j<=H;j++){
  const B=[];
  for(const a of A)for(let h=0;h<2;h++){
   const v=a.u+BigInt(h)*P[a.t],e=Number(v&1n),run=e?a.run+1:0,t=a.t+e;
   if(run>2||P[t]<Q[j])continue;
   const x=a.x+BigInt(h)*Q[j-1],u=e?(3n*v+1n)/2n:v/2n,word=(2*a.word+e)&7;
   const b=a.b||(j>=3&&word===4&&2n*P[t]<3n*Q[j]&&2n*u-1n<3n*x);
   B.push({x,u,t,run,word,b,g:a.g||cover(x,u,t,j,e)});
  }
  A=B;
  if(j===30||j===40||j===50||j===64)out.push([j,A.length,A.filter(x=>x.b).length,A.filter(x=>x.g).length,A.filter(x=>x.g&&!x.b).length,A.filter(x=>x.b&&!x.g).length]);
 }return out;
}
return [13,14,15,16,17,18,19].map(R=>[R,probe(64,R).at(-1)]);
})();

if(String(results.map(([r,z])=>z[3]))!=="29411,29411,29425,29452,29452,29469,29509")throw Error(results);
const T=n=>n&1n?(3n*n+1n)/2n:n/2n;
let n=532637735901921275n,u=n,v=519479624667351167n,p=0n,q=0n,word="";
for(let j=0;j<61;j++){p=u;u=T(u);if(u<n)throw Error("drop");}
for(let j=0;j<15;j++){q=v;word+=v&1n;v=T(v);}
if(u!==936119151519238865n||v!==u||p===q||word!=="111111101001100")throw Error("join");
```
