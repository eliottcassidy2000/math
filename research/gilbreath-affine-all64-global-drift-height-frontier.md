# All 64 masks: the complete six-point drift–height frontier

[Euler's full frontier for masks 23/232](https://github.com/eliottcassidy2000/math/blob/17847772f2bc7dfaba3b9b3e69762b8295d6b8d9/research/gilbreath-affine-mask23-full-positive-drift-frontier.md) has six points. Allowing every valid depth-six binary mask still gives six, but moves both intermediate points substantially left:
```
drift                  peak     one (mask,U,V)
30                     523272   (23,18,523272)
60                     127620   (23,30,127620)
240                    180      (23,180,30)
544320000              126      (43,84,126)
22127616000            108      (212,102,108)
2^8·3^93·5^27          18       (232,12,18)
```
This is the complete numerical frontier of the all-prime wheel model for positive even drift and distinct positive even initial gaps. It is not a claim about actual prime runs or uniqueness of attaining tapes.

**Why the huge drift search is finite and small.** Order U<V for all masks other than 23/232 by using complement if necessary. Let w be the number of ones and B=8U+w(V−U). By the original small-prime caps, 30|h. For the 62 other masks, the [mod-7 audit](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md) forces 7|h. Every prime factor of h divides B, since otherwise the block starts cover the whole field. Hence at peak below 180 only 2,3,5,7 can divide h (B is a positive multiple of 210 below 1470). With peak ≥180 an outside mask can improve the known frontier only at drift 210, with peak <127620. That single drift is ruled out by the finite sieve below.

For primes not dividing h the phase-zero-centered shifts are r(r−8)+(2wr−16s_r)(V−U)/h, where s_r counts earlier ones. A common translation must be entirely nonsquares. For primes 3,5,7 dividing h the linear flat test is B≡0 and that the eight phase offsets omit at least one residue. At p=2 even heights suffice. The finite quadratic bank through 1019 leaves six outside masks with a nonempty row at every prime and exactly 42 candidate height pairs below 180 after the flat checks and the zero-vs-nonzero ratio check. Every such pair has B=840 and peak ≥108. Thus for all 42 pairs the already known drift at peak 108 (14414711956470000000) is a valid upper cap; for peaks ≥126 we can use Euler's lower cap 32256000000. Under the respective caps, precisely 36 extra signed tapes pass the finite bank. Only two record points are needed: the cheapest passing record at peak 126 and the cheapest at peak 108 already dominate the other 34. Both survive all primes through 600000; above that, the [uniform eight-shift Weil tail](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md) applies, since these drifts have no prime factors above 7.

## Exact replay
```js
const masks=Array.from({length:256},(_,b)=>b).filter(b=>b!==23&&b!==232&&
 [0,1].every(i=>[0,2,4,6].reduce((s,j)=>s^((b>>(i+j))&1),0)));
const limit=600000, C=new Uint8Array(limit+1),ps=[];
for(let p=2;p<=limit;p++)if(!C[p]){
 for(let j=p*p;j<=limit;j+=p)C[j]=1;
 if(p>=11)ps.push(p);
}
const small=ps.filter(p=>p<=1019),mod=(x,p)=>(x%p+p)%p;
function forms(b){
 let s=0,w=0;for(let r=0;r<8;r++)w+=b>>r&1;
 return Array.from({length:8},(_,r)=>{
   let out=[r*(r-8),2*w*r-16*s];s+=b>>r&1;return out;
 });
}
const flat=(b,u,v,p)=>{
 let s=0,z=new Set();for(let r=0;r<8;r++){z.add(s%p);s+=b>>r&1?v:u;}
 return s%p===0&&z.size<p;
};
function tab(p,F){
 const Q=new Uint8Array(p).fill(1),T=new Uint8Array(p);
 for(let i=0;i<p;i++)Q[i*i%p]=0;
 for(let d=0;d<p;d++){
  const S=F.map(([a,b])=>mod(a+b*d,p));
  for(let x=0;x<p;x++)if(S.every(y=>Q[(x+y)%p])){T[d]=1;break;}
 }
 return T;
}
function pow(x,n,p){let y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;}
const H=14414711956470000000n, G=[];
function gen(h,j){if(j===4){G.push(h);return;}
 const p=[2n,3n,5n,7n][j];for(h*=p;h<H;h*=p)gen(h,j+1);}
gen(1n,0);
let mt=[],hits=[],pairs=0;
for(const b of masks){
 const f=forms(b), W=[];
 for(const p of small){
  const T=tab(p,f);if(!T.some(Boolean))break;
  W.push([p,BigInt(p),T,Array.from({length:p},(_,i)=>i?pow(i,p-2,p):0)]);
 }
 if(W.length!==small.length)continue;
 mt.push(b);
 const ok=(h,d)=>W.every(([p,P,T,I])=>T[d*I[Number(h%P)]%p]);
 const low=Array.from({length:105},(_,k)=>{
  for(let u=2;u<=210;u+=2)if([3,5,7].every(p=>flat(b,u,u+2*k,p)))return u;
  return 0;
 });
 for(let d=2;d<127620;d+=2){
  const u=low[d/2%105];
  if(u&&u+d<127620&&ok(210n,d))throw Error('210 candidate');
 }
 for(let v=4;v<180;v+=2)for(let u=2;u<v;u+=2){
  const d=v-u;
  if(![3,5,7].every(p=>flat(b,u,v,p))||
      !W.every(([p,_,T])=>d%p?T.slice(1).some(Boolean):T[0]))continue;
  pairs++;
  if(v<108)throw Error('new low peak');
  const cap=v<126?H:32256000000n;
  for(const h of G)if(h<cap&&ok(h,d))hits.push([h,b,u,v]);
 }
}
hits.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
if(String(mt)!=='43,77,113,142,178,212'||G.length!==51408||
 pairs!==42||hits.length!==36)throw Error('census');
let peak=180, records=[];
for(const [h,b,u,v] of hits)if(v<peak){peak=v;records.push([String(h),b,u,v]);}
if(JSON.stringify(records)!=='[["544320000",43,84,126],["22127616000",212,102,108]]')
 throw Error(records);
// Direct quadratic-character replay for the two lower-bound record witnesses.
for(const [hs,b,u,v] of records){
 const h=BigInt(hs),F=forms(b);
 for(const p of ps){
  const inv=pow(Number(h%BigInt(p)),p-2,p);
  const D=(v-u)*inv%p,S=F.map(([a,b])=>mod(a+b*D,p));
  let x=0;
  while(x<p&&!S.every(y=>pow((x+y)%p,(p-1)/2,p)===p-1))x++;
  if(x===p)throw Error([hs,p]);
 }
}
```
This replay uses the prior 7-wheel certificate only to narrow to drifts divisible by 210. No conditioning on the location or existence of prime runs is built into the model.
