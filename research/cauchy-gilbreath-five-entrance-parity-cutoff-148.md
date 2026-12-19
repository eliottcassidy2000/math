# Five anchored launches cool at depth 148, with exact parity dates

At the actual prefix ending at 299,903, five arbitrary appended half-gaps in [0,64] cool by common depth **148**, and (3,1,64,30,1) is still hot at 147. The only top parity mask attaining 148 is 19 (least significant bit is the first launch). The earliest phase-specific worst date is 117, at mask 21.

This combines the [exact fifth-coordinate fiber](./gilbreath-five-launch-exact-fiber-cooling-999983.md) with [binary-prefix exit](./weil-gilbreath-binary-prefix-exit-exact-fiber-compression.md), but keeps the entrance parity when recording each exit. The triangular mod-2 affine update is invertible, so the four current prefix parities and the chosen fifth parity identify the five entrance bits. After a given prefix becomes binary under the binary external input, the only quantity needed from the remaining fifth-coordinate fiber is its maximum **of each parity separately**. Computing that maximum from the exact fiber preserves an attaining history. Its remaining cooling time is the date of the (M−1)-st incoming one if M≥2, or zero additional time if already binary. The computation before exit uses intervals and exact bitmasks for holes (peak 429); it does not guess an interval hull.

## What the dates buy for the next batch

The entire renewed boundary parity is determined by the five top bits. Apply the usual uniform sufficient pulse price to that exact boundary, starting either at the common date 148 or at the date associated with the phase. Only then take the maximum across the 32 phases.

| next batch | forgetting date–phase correlation | retaining it |
|---:|---:|---:|
| 15 | 1,436 | 1,414 |
| 25 | 2,877 | 2,845 |
| 31 | 3,219 | 3,196 |
| 63 | 8,248 | 8,232 |
| 110 | 20,465 | 20,441 |
| 120 | 22,830 | 22,805 |
| 127 | 24,561 | 24,546 |

The mask-19 lower witness is a literal capped launch. These are exact entrance cooling dates and sufficient subsequent dates, not an improvement to the overall multistage append record. All actual prime information enters through the observed old edge, and the later cap remains hypothetical.

```js
const X=299903,S=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!S[p]){
 if(p>2)P.push(p);
 for(let j=p*p;j<=X;j+=p)S[j]=1;
}
const B=new Uint8Array(P.length-1);
for(let j=1;j<P.length;j++){
 let h=(P[j]-P[j-1])/2;
 for(let i=0;i<j;i++){const a=h;h=Math.abs(h-B[i]);B[i]=a;}
}
if(B.subarray(8).some(x=>x>1))throw Error("entrance");

function run(B){
const H=64,K=4,q=65,n=q**K,enc=(a,b)=>(a+1)<<7|b,pulse=Array.from({length:66},(_,a)=>1n<<BigInt(a)),full=(l,u)=>pulse[u+1]-pulse[l];
let a=new Uint16Array(n),na=new Uint16Array(n),A=new Uint32Array(n),N=new Uint32Array(n),cnt=n;
let holes=new Map(),extra=new Map(),peak=0;const T=new Int32Array(32),reach=Array.from({length:32},(_,m)=>m),cache=new Map();
const prior=new Uint8Array(32);
for(let t=0;t<B.length&&cnt;t++){
 for(let m=0;m<32;m++)prior[reach[m]]=m;
 let c=0;
 for(let i=0;i<cnt;i++){
  const ix=t?A[i]:i, w=t?a[ix]:enc(0,H);let x=ix,z=0,f=1,h=B[t],bc=true,mas=0;
  for(let j=0;j<K;j++){const v=x%q;x=(x-v)/q;if(v>1)bc=false;mas|=(v&1)<<j;const u=Math.abs(h-v);z+=u*f;f*=q;h=v;}
  const L=(w>>7)-1,U=w&127;let bit=holes.get(ix);
  if(bc&&t>=8){
    let pulses=cache.get(t*16+mas);if(!pulses){pulses=[t];let s=mas;for(let u=t;u<B.length;u++){
      if(s&8)pulses.push(u+1);s=(s^((s<<1)&15)^(B[u]&1));
    }cache.set(t*16+mas,pulses);}
    for(let p=0;p<2;p++){
      let M=U-((U-p)&1);if(bit!==undefined)while(M>=L&&!(bit&pulse[M]))M-=2;
      if(M>=L){let depth=pulses[Math.max(0,M-1)];if(depth===undefined)throw Error("boundary too short");let m=prior[mas|(p<<4)];T[m]=Math.max(T[m],depth);}
    }
    continue;
  }
  let fl=Math.abs(L-h),fu=Math.abs(U-h),l=L<=h&&h<=U?0:Math.min(fl,fu),u=Math.max(fl,fu);
  if(bit!==undefined){let bb=0n;l=H+1;u=-1;for(let j=L;j<=U;j++)if(bit&pulse[j]){const v=Math.abs(j-h);bb|=pulse[v];l=Math.min(l,v);u=Math.max(u,v)}bit=bb===full(l,u)?undefined:bb;}
  const e=na[z];
  if(!e){na[z]=enc(l,u);N[c++]=z;if(bit!==undefined)extra.set(z,bit);}
  else{const p=(e>>7)-1,r=e&127,old=extra.get(z),x=Math.min(p,l),y=Math.max(r,u);
   if(bit!==undefined||old!==undefined||u+1<p||r+1<l){const zz=(old??full(p,r))|(bit??full(l,u));if(zz===full(x,y))extra.delete(z);else extra.set(z,zz);}
   na[z]=enc(x,y);
  }
 }
 if(t)for(let i=0;i<cnt;i++)a[A[i]]=0;
 [a,na]=[na,a];[A,N]=[N,A];[holes,extra]=[extra,holes];extra.clear();cnt=c;peak=Math.max(peak,holes.size);
 for(let m=0;m<32;m++)reach[m]=(reach[m]^((reach[m]<<1)&31)^(B[t]&1));
}
if(cnt)throw Error("unfinished");return {T:Array.from(T),max:Math.max(...T),peak};
}
const R=run(B.slice(0,440));
const want=[120,126,131,147,126,120,130,144,124,131,129,146,137,125,127,144,119,125,129,148,127,117,129,146,123,130,130,146,131,124,127,145];
if(String(R.T)!==String(want)||R.peak!==429)throw Error(JSON.stringify(R));
let a=[3,1,64,30,1],first=0;
for(;first<440;first++){
 if(first>=8&&a.every(x=>x<=1))break;
 for(let j=4;j>=0;j--)a[j]=Math.abs(a[j]-(j?a[j-1]:B[first]));
}
if(first!==148)throw Error("lower witness");
const V=[];
for(let m=0;m<32;m++){
 let v=Uint8Array.from(B,x=>x&1);
 for(let j=0;j<5;j++){const y=new Uint8Array(v.length+1);y[0]=(m>>j)&1;
  for(let i=0;i<v.length;i++)y[i+1]=y[i]^v[i];v=y;}
 V.push(v);
}
const C=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;
function finish(v,d,c){while(c>0&&d<v.length)c-=v[d++];return c>0?Infinity:d;}
const Z=[15,25,31,63,110,120,127].map(k=>[k,Math.max(...V.map(v=>finish(v,148,C(k)))),Math.max(...V.map((v,m)=>finish(v,R.T[m],C(k))))]);
if(String(Z)!=="15,1436,1414,25,2877,2845,31,3219,3196,63,8248,8232,110,20465,20441,120,22830,22805,127,24561,24546")
 throw Error(JSON.stringify(Z));
console.log(R,Z);

```
