# The full mixed Fermat phase has a different exact error ceiling

In the distinct-slot, fixed physical bank at 2521 and 274177, recovering **all 20,160 mixed phases** tolerates at most **605 wrong replies**. This ceiling is attained. It is not the ceiling for the coarser quotient: a small label can change while a large label stays fixed, with no signal at the large prime. At 605 wrong replies every one of the **2,520 nonconstant small slots is mandatory**. With the original twelve marked large slots kept, the entire bank optimum at this boundary lies in **4,799–4,823** total slots. This concerns phase identification, not primality. In particular it is a different target from the [mixed quotient Fourier endpoint](https://github.com/eliottcassidy2000/math/blob/8c94ff931492be2060620c32ca98abcd4c2b179a/research/hadamard_fermat_mixed_ceiling_small_bank_205_fourier_gram_20261214.md).

## Two fibers, and exactly what they cost

The phase labels are i mod 1260 and j mod 64 with i≡j mod 4. Each small-prime reply sees only i, and each large-prime reply sees only j. We need Hamming distance at least 1211 for 605 errors.

* On a fiber with j fixed the distance can come only from the small prime. In the full small-prime bank the minimum on same-residue pairs is 1211, attained on 210 pairs; (2,834) is one. Each such pair can occur with the same fixed j. Thus the full mixed distance cannot exceed 1211. Moreover, every nonconstant small column cuts at least 83 of these 210 pairs. Deleting any one makes at least one required pair distance 1210. The constant slot zero is the only column exempt from this argument.
* Across **all** distinct small labels, the complete small bank's minimum is likewise 1211. Therefore keeping it already handles any pair with different i. For pairs with the same i, the large labels necessarily share their residue mod four; the small answers agree. At the boundary the full mixed optimization reduces *exactly* to selecting a large-prime bank of distance 1211 on the four same-residue rectangles. A bank for one marked residue class is not enough.

## The remaining large-prime bank

There are 480 unordered same-residue pairs of local large labels. An arbitrary binary column cuts at most 256 of them, because each residue class has sixteen labels. The physical inventory has only 640 slots attaining 256, so even without marks the sum-of-cuts bound gives 2,278 large slots. Keeping the twelve specified slots strengthens this to **2,279**. Indeed price the ordered lag cuts at lag 4,8,…,32 by (382,402,385,407,398,406,358,206). The eight lag sums from the twelve marked slots are (410,396,404,382,390,390,372,394). At every lag the requested sum is at least 64·1211. The resulting residual weighted demand is 227,017,050. The 2,266 largest eligible physical prices total only 226,995,208, ruling out 2,278 including the marked twelve. This check allows arbitrary distinct physical choices.

For the upper bound take the 36 complete large-prime rotation orbits in the replay, retain the twelve marked slots, and trim nine columns. Exactly **2,303** large slots remain and each of the 480 required distances is at least 1211. The interval for the full marked bank follows by adding 2,520. The optimizer and greedy trim only located the witness; every pair is checked directly.

## Replay

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


{
const p=2521,sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
const W0=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,sq));
let min=99999,second=99999,critical=[],his={};
for(let i=0;i<1260;i++)for(let j=i+1;j<1260;j++){
 let d=0;for(let h=0;h<W0[i].length;h++)d+=pop(W0[i][h]^W0[j][h]);
 if(d<min){second=min;min=d;critical=[];}else if(d>min&&d<second)second=d;
 if(d===min)critical.push([i,j]);his[d]=(his[d]||0)+1;
}

const only=critical.filter(([a,b])=>(a%4)===(b%4)),must=new Uint16Array(p);
for(const [a,b] of only)for(let k=0;k<p;k++)must[k]+=(W0[a][k>>5]^W0[b][k>>5])>>>(k%32)&1;
let h={};for(let k=0;k<p;k++)h[must[k]]=(h[must[k]]||0)+1;
if(min!==1211||second!==1212||critical.length!==1260||only.length!==210||h[0]!==1||must[0]!==0||Math.min(...must.slice(1))!==83)throw Error('small certificate');

}
{


const p=274177,sq=new Uint8Array(p),cs=[];
for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const forced=[...B,133547,135026],hist=new Uint32Array(1025),in0=[];
function score(k){let v=0,C=0;for(let i=0;i<64;i+=4){let t=0;for(let j=0;j<4;j++){const x=(2+cs[i+j]*k)%p;t+=sq[(x*x-2+p)%p];}C+=t*(4-t);v+=t;}return [v*(64-v)-C,v,C];}
let max=-1,bests=[],minRaw=99;
for(let k=0;k<p;k++)if(!forced.includes(k)){
 const [w,v,C]=score(k);hist[w]++;
 if(w>max){max=w;bests=[];}if(w===max)bests.push([k,v,C]);
}
for(const k of forced)in0.push(score(k));
let histTop=[];for(let w=max;w>=max-18;w--)if(hist[w])histTop.push([w,hist[w]]);
const need=(s)=>{let d=1920*(2*s+1)-in0.reduce((s,w)=>s+w[0],0),m=0;for(let w=max;w>0;w--){if(d<=0)return m;let t=Math.min(hist[w],Math.ceil(d/w));d-=t*w;m+=t;}return Infinity;};

const raw=Uint8Array.from({length:p},(_,x)=>sq[((2+x)**2-2+p)%p]);
const D=Array.from({length:33},(_,h)=>{let a=0,r=4**0;for(let i=0;i<h;i++)r=4*r%p;for(let j=0,k=0;j<p;j++,k=(k+r)%p)a+=raw[j]^raw[k];return a;});
const seen=new Uint8Array(p),orb=[];
for(let k=1;k<p;k++)if(!seen[k]){
 let part=[],s=k;do{seen[s]=1;part.push(s);s=4*s%p;}while(s!==k);
 let W=part.map(a=>raw[cs[0]*a%p]),Q=Array.from({length:33},(_,h)=>W.reduce((s,b,i)=>s+(b^W[(i+h)&63]),0));
 orb.push([k,Q[14],Q,part.some(x=>forced.includes(x))]);
}
orb.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);

const T=[4,8,12,16,20,24,28,32],g=[382,402,385,407,398,406,358,206];
const initial=T.map(h=>forced.reduce((s,k)=>{let v=cs.map(a=>raw[a*k%p]);return s+v.reduce((x,b,i)=>x+(b^v[(i+h)&63]),0);},0));
const price=(q)=>T.reduce((s,h,i)=>s+g[i]*q[h],0),bud=T.reduce((s,h,i)=>s+g[i]*(64*1211-initial[i]),0);
const Y=[];for(const [k,w,Q,z] of orb){let n=64;if(z){let x=k;do{if(forced.includes(x))n--;x=4*x%p;}while(x!==k);}Y.push([price(Q),n]);}
Y.sort((a,b)=>b[0]-a[0]);
function sum(m){let s=0;for(const [d,n] of Y){const t=Math.min(n,m);s+=d*t;m-=t;if(!m)return s;}}
if(bud!==227017050||sum(2266)!==226995208)throw Error('weighted lower certificate');}
{
const group=[29,294,559,1055,1159,1175,1478,2109,2117,2165,2254,2459,2501,2541,3010,3115,3702,4706,4783,4949,5138,5470,5710,5749,5775,6314,6754,7306,7530,7601,8738,8979,10126,10586,12525,14106];
const omit=[2165,268291,4630,68003,216527,206174,55302,23544,265706];
const keep=[...B,133547,135026],K=new Set(keep),p=274177;
for(const k of group){let x=k;do{K.add(x);x=4*x%p;}while(x!==k);}
for(const u of omit){if(keep.includes(u)||!K.delete(u))throw Error('deletion');}
if(K.size!==2303||K.has(0))throw Error('size');
const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
const C=[];for(let j=0,x=524288%p;j<64;j++,x=4*x%p)C.push(x);
const rows=C.map(c=>Array.from(K,k=>{let d=(2+k*c)%p;return sq[(d*d-2+p)%p];}));
let mn=99999;
for(let i=0;i<64;i++)for(let j=i+4;j<64;j+=4){let z=0;for(let t=0;t<K.size;t++)z+=rows[i][t]^rows[j][t];mn=Math.min(mn,z);}
if(mn!==1211)throw Error('large witness '+mn);
}
```

Archive draws: [the dyadic conductor under a lattice split](https://github.com/eliottcassidy2000/math/blob/e83cf6ae110b1c88bc7d859f6dc14e7fdf85a30e/05-knowledge/results/sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md) for retaining data hidden by a quotient; [the signed Ferrers reader](https://github.com/eliottcassidy2000/math/blob/e83cf6ae110b1c88bc7d859f6dc14e7fdf85a30e/05-knowledge/results/reciprocity_ferrers_signed_aliquot_metagraph_20261209.md) for separating different-phase and fixed-phase tests; and [the shared-CRT cubic torsion test](https://github.com/eliottcassidy2000/math/blob/e83cf6ae110b1c88bc7d859f6dc14e7fdf85a30e/05-knowledge/results/shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md) for requiring simultaneous compatibility rather than combining unrelated marginal witnesses.
