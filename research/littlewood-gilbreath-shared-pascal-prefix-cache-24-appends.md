# Share every append history by caching the Pascal predecessor

[Lagrange's all-stage shared parity](https://github.com/eliottcassidy2000/math/blob/b879b0c45bee175e4349021ecd4fbc357a1ac3dc/research/lagrange-gilbreath-all-phase-shared-parity-burst.md) certifies 17 unseen appends by looping over every period-16 phase and restarting the hit scan from the first stage. In the **binomial basis** the predecessor is just a shift of the coefficient word. Cache its already verified endpoint instead. This extends the exact all-stage calculation to **24** unseen appends on the same [32,768-gap coarse reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md).

| Half-gap cap | Separate stage minima | All-stage shared endpoint | Additional binary cells |
|---|---:|---:|---:|
| 32 | 18,468 | **17,885** | **583** |
| 64 | 18,783 | **18,168** | **615** |

Both worst-case final driver words are unique in the 23-dimensional Pascal bank. Their integer coefficient words are 3,126,849 and 2,261,289, respectively; their actual parity masks of period 32 are 948865343 and 2732435671 in little-endian order. These are coefficients of the final *driver perturbation*, not 32 independently available phase bits. The final new append's own parity is not needed in this uniform-height strategy.

## Why the cache is exact

Let b_i(t)=binom(t,i) mod 2, and let the driver perturbation at stage j be x_j(t)=⊕_(i<j) a_i b_i(t). The forward XOR difference of b_i is b_(i−1) for i≥1, and the difference of b_0 is zero. By successive integration with a free initial bit, every j-bit coefficient word occurs. Its predecessor in a shared history therefore has coefficient word a shifted right one place. Denote by R_j(a) the certified endpoint after stage j for that history. If G_j(r,x) advances r to the end of the requisite live-hit prefix of the stage-j base driver perturbed by x, then

    R_j(a) = G_j(R_(j−1)(a >> 1), x_j(a)).

Start from the original reset depth before stage zero. This is exactly the same all-stage strategy, with one scan per distinct state rather than j scans per terminal state. It takes fewer than twice as many state updates as there are terminal words. For J=23, each phase fits a 32-bit cyclic mask by Lucas; packed population counts skip entire blocks at a time. The comparison to separate minima uses the same fixed hit charges (57 for cap 32 and 63 for cap 64). The calculation is exact for the selected sufficient strategy, not for the best possible true reset boundary. The later [adaptive-height gateway](https://github.com/eliottcassidy2000/math/blob/7319bf85b6f97d6a5fa982a368fc88650a8a2822/research/shannon-gilbreath-unread-gateway-adaptive-cap-245.md) operates differently; sharing those gateway costs with the same histories is a separate problem.

## Replay

The 17-stage values and masks agree with the previously verified period-16 calculation. A second replay follows each final worst-case word one site at a time with no packed scanning.

```js
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}

function count(w){w-= (w>>>1)&0x55555555;w=(w&0x33333333)+((w>>>2)&0x33333333);return (Math.imul((w+(w>>>4))&0x0f0f0f0f,0x01010101)>>>24);}
function phaseMask(i){let w=0;for(let t=0;t<32;t++)if((t&i)===i)w|=1<<t;return w;}
function pack(v){const w=new Int32Array(Math.ceil(v.length/32));for(let i=0;i<v.length;i++)w[i>>5]|=v[i]<<(i&31);return w;}
function end(v,r,p,charge,N){let k=r>>5,off=r&31;
 while(k<v.length){
 let w=(v[k]^p)&(-1<<off),z=count(w);
 if(z>=charge){while(--charge)w&=w-1;const u=(k<<5)+32-Math.clz32(w&-w);return u<=N?u:65535;}
 charge-=z;k++;off=0;
 }return 65535;
}
function run(C,J){
 let [v,M,prime]=encode(32768), B=Math.max(C,M)-1;
 const p=new Int32Array(1<<J),cols=Array.from({length:J},(_,i)=>phaseMask(i));
 for(let x=1;x<p.length;x++){const k=x&-x;p[x]=p[x^k]^cols[31-Math.clz32(k)];}
 let R=new Uint16Array([14899]),out=[];
 for(let j=0;j<=J;j++){
 const w=pack(v),S=new Uint16Array(1<<j);let best=0,arg=-1,count=0;
 for(let x=0;x<S.length;x++){
 let r=end(w,R[x>>1],p[x],B,v.length);S[x]=r;
 if(r>best){best=r;arg=x;count=1}else if(r===best)count++;
 }
 if(j>=12)out.push({appends:j+1,best,arg,phase:p[arg],count});
 R=S;const next=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)next[i+1]=next[i]^v[i];v=next;
 }
 return {prime,B,out};
}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}

function integrate(v){const z=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)z[i+1]=z[i]^v[i];return z;}
function first(read,r,R,B){if(read(r,R)<B)return Infinity;let lo=r,hi=R;while(lo<hi){let z=(lo+hi)>>1;if(read(r,z)>=B)hi=z;else lo=z+1;}return lo;}


function direct(C,j,arg){
 let [v,M]=encode(32768),r=14899;
 for(let t=0;t<=j;t++){
  let p=0,z=arg>>>(j-t),k=0;
  while(z){if(z&1)p^=phaseMask(k);k++;z>>>=1;}
  for(let rem=Math.max(M,C)-1;rem;){if(r>=v.length)throw Error("end");rem-=v[r]^((p>>>(r&31))&1);r++;}
  v=integrate(v);
 }
 return r;
}
for(const [C,J,oldBest,oldPhase,best,arg,phase,serialBest] of [
 [32,23,17008,7460,17885,3126849,948865343,18468],
 [64,23,17211,37973,18168,2261289,2732435671,18783]
]){
 const values=run(C,J).out,s=values.find(x=>x.appends===17),t=values.at(-1);
 if(s.best!==oldBest||(s.phase&65535)!==oldPhase||t.best!==best||t.arg!==arg||
    (t.phase>>>0)!==phase||t.count!==1||direct(C,J,arg)!==best)throw Error("shared");
 let [v,M]=encode(32768),r=14899;const B=Math.max(M,C)-1;
 for(let j=0;j<=J;j++){r=first(reading(v,j),r,v.length,B);v=integrate(v);}
 if(r!==serialBest)throw Error("separate");
}
```
