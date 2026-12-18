# Exact first-height minimum across all phase masks at drift 30

Euler's [normalized mask-23 minimum](https://github.com/eliottcassidy2000/math/blob/de107f674a8db230dfd0d36925706fe35b077cee/research/gilbreath-affine-mask23-minimum-normalized-height.md) assumes both initial gaps are positive multiples of 30. Drop that restriction and allow **all 64 admissible depth-six masks**, still with positive common drift exactly 30 and two distinct positive even initial heights. The least possible maximum initial height for an all-wheel admissible tape is **523272**. With heights in increasing order, the unique minimizing data are (u,v,b)=(18,523272,23). The word always uses u at zero bits, v at one bits. This minimum concerns the initial block, not the maximum over later blocks, and not arbitrary drifts.

For a prime p not dividing 30, normalize by multiplying the gaps by 1/30 mod p. If w is the number of ones and s_r the number of ones before phase r, subtracting the phase-zero discriminant gives exactly
```
r(r−8)+(2wr−16s_r)(v−u)/30.
```
A common translation of these shifts must be entirely nonzero nonsquares. At 7, testing the complete difference register leaves only masks 23 and 232 (after ordering the names of the two heights). At 3 and 5 the drift vanishes. If the block sum is nonzero, block starts cover every residue. Otherwise the eight within-block partial sums must omit at least one residue. This latter test depends only on (u mod 30, (v−u) mod 30) for even heights. For each positive even difference δ, the least permitted u is sufficient for a lower-bound search: every larger lift has the same odd-prime tests for p∤30 and no smaller peak.

The replay proves the lower bound through prime 1019, then checks the survivor through 4096. Mask 23 has at most five different shifts as integer affine forms, so the quadratic-character expansion from the [original existence proof](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md) leaves at least p−49√p−80>0 for p>4096. No prime occurrence assumption is used.

```js
const mod=(x,p)=>(x%p+p)%p;
const M=4096,S=new Uint8Array(M+1), P=[];
for(let p=2;p<=M;p++)if(!S[p]){
 if(p>=7)P.push(p);
 for(let j=p*p;j<=M;j+=p)S[j]=1;
}
const masks=Array.from({length:256},(_,b)=>b).filter(b=>[0,1].every(i=>
 [0,2,4,6].reduce((s,j)=>s^((b>>(i+j))&1),0)));
const bits=(b,i)=>(b>>i)&1;
function build(p,b){
 const Q=new Uint8Array(p).fill(1);
 for(let i=0;i<p;i++)Q[i*i%p]=0;
 let inv=1;while(inv*30%p!==1)inv++;
 let s=0,w=0;
 for(let j=0;j<8;j++)w+=bits(b,j);
 const L=Array.from({length:8},(_,r)=>{
  const q=[r*(r-8),2*w*r-16*s];s+=bits(b,r);return q;
 });
 return d=>{
  const D=mod(d,p)*inv%p;
  const K=L.map(([c,e])=>mod(c+e*D,p));
  for(let x=0;x<p;x++)if(K.every(k=>Q[(x+k)%p]))return true;
  return false;
 };
}
function low(b,u,v,p){
 let s=0,seen=1;
 for(let i=0;i<8;i++){
  s=(s+(bits(b,i)?v:u))%p;seen|=1<<s;
 }
 return s===0 && seen!==(1<<p)-1;
}
const live=masks.filter(b=>{
 const f=build(7,b);return Array.from({length:7},(_,d)=>d).some(f);
});
if(String(live)!=='23,232')throw Error(live);
const hits=[], H=523272;
for(const b of live){
 const L=Array.from({length:15},(_,j)=>{
  for(let u=2;u<=30;u+=2)
   if(low(b,u,u+2*j,3)&&low(b,u,u+2*j,5))return u;
  return 0;
 });
 const bank=P.filter(p=>p<=1019).map(p=>{
  const f=build(p,b);
  return [p,Array.from({length:p},(_,d)=>f(d))];
 });
 for(let d=2;d<H;d+=2){
  const u=L[(d/2)%15];
  if(u&&u+d<=H&&bank.every(([p,f])=>f[d%p]))hits.push([u,u+d,b]);
 }
}
if(JSON.stringify(hits)!=='[[18,523272,23]]')throw Error(hits);
for(const p of P)if(!build(p,23)(523254))throw Error(p);
```

Separate unrestricted-drift lower bound: above 23 and with all-wheel admissibility, any positive even drift is a multiple of 30 by the mod-3 and mod-5 caps. The tests at 3 and 5 alone yield no distinct pair below max height 18; at height 18 they allow exactly u=12,v=18. At 7 only masks 23 and 232 survive for that pair when the drift may vary. These statements follow by running low(b,u,v,p) over 2≤u<v≤18 even, then enumerating eight phases and all seven blocks for each possible drift residue mod 7. They do not certify an unrestricted drift attaining 18.
