# Exact phase cooling from the adjacent old tape

This combines the [adjacent old tape and growing clock](https://github.com/eliottcassidy2000/math/blob/bf5cabb9b4853651fb61558be0bfc61fa31a4f56/research/gilbreath-adjacent-old-tape-smallest-dyadic-clock.md) with the [dynamic inverse-Pascal phase decoder](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_exact_pascal_phase_decoder_for_binary_blocks_20261214.md). The earlier parity decoder was used on known old row bits. Here only neighboring differences of that row are retained. It obtains a sharper result than independent two-tap clocks from the same stored data.

For the old cold suffix X store E=DX, D=1+S, and fix age s. A compatible future age-s parity Y satisfies D^(s+1)Y=E. Set k=s+1 and A the smallest dyadic size at least k. The adjacent-tape two-tap test multiplies by D^(A−k) and only requires D^A Y=D^(A−k)E. The discarded information is exactly A−k bits when the aperture has at least A cells. More precisely, keep the first A−k entries of E as well as D^(A−k)E and then recover E uniquely by forward recurrence: both endpoint coefficients of D^(A−k) are 1. This is sharp by rank, since on a length-L aperture the two-tap system has L−A independent equations while the k-step system has L−k. A larger dyadic stride provides no new equations on that same full aperture: its long difference is the XOR of successive A-step links.

Rather than discard those bits, solve D^kY=E from zero initial register, then fold a streaming min-sum counter on its exact periodic kernel. Consecutive ages still advance only after supplying H−1 binary ones (H is the same height cap as before); the actual pattern is binary only after its already-certified boundary. Every full E solution passes the two-tap relaxation, so the replacement is never weaker. The counter optimizes over all parity assignments compatible with the retained tape, not over actual integer gap completions. Optionally one old X cell recovers all of X, since adjacent XOR differences have exactly the constant kernel. The unmarked tests below do not read that bit.

## Finite replay

On primes through 30,000 and the same cold-suffix starting eligibility and full-gap cap 64 used in the earlier comparison:

| Appends | Common-horizon two taps | Adjacent-tape two taps | Adjacent-tape exact phases |
|---:|---:|---:|---:|
| 8 | 2,496 | 2,617 | 2,621 |
| 16 | 1,476 | 1,887 | 1,911 |
| 32 | 0 | 116 | 220 |

All listed forecasts were made without reading the new wall heights. All starts counted in this replay with enough future primes happen to obey the full-gap cap. The cap and a long binary suffix remain hypotheses, and this is not a comparison against the separately stronger worst-mask method or a proof of Gilbreath.

```js

function makeCounter(A,k){
 const levels=[];
 for(let n=A;;n>>=1){levels.push({n,k,a:new Int32Array(n),b:new Int32Array(n)});if(n===1)break;if(k>n/2)k-=n/2;}
 return (j,v)=>{
  const z=levels[0];(v?z.a:z.b)[j]++;
  for(let i=0;i+1<levels.length;i++){
   const {n,k,a,b}=levels[i],h=n>>1;j%=h;
   const l=a[j],r=a[j+h],u=b[j],v=b[j+h];
   levels[i+1].a[j]=k<=h?l+r:Math.min(l+r,u+v);
   levels[i+1].b[j]=k<=h?u+v:Math.min(l+v,u+r);
  }
  const f=levels.at(-1);return f.k?Math.min(f.a[0],f.b[0]):f.a[0];
 };
}
function census(N=30000,B=32,Ts=[8,16,32]){
 const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const stats=Ts.map(T=>({T,B,starts:0,cert:0,actual:0,both:0,first:null,lastMiss:null}));
 const F=new Uint32Array(p.length);let L=0;const maxT=Math.max(...Ts);
 const dist=Array.from({length:maxT},(_,s)=>{
  const k=s+1;let A=1;while(A<k)A*=2;const taps=[];
  for(let j=k;j;j=(j-1)&k)taps.push(j);
  return {k,A,taps};
 });
 for(let i=2;i<p.length;i++){
  let a=(p[i]-p[i-1])/2,hot=-1,M=1;
  for(let j=0;j<=L;j++){const o=F[j];F[j]=a;M=Math.max(M,a);if(a>1)hot=j;a=Math.abs(a-o);}
  L++;if(F[L-1]>1)throw Error('initial apex');
  const m=hot+1,W=L-m;if(!W)continue;
  let b=0,succ=0,cap=Math.max(M,B);
  const E=new Uint8Array(W-1);for(let j=0;j<E.length;j++)E[j]=F[m+j]^F[m+j+1];
  let stop=false;
  for(let s=0;s<maxT&&!stop;s++){
   const {k,A,taps}=dist[s],len=W+s;if(b>=len)break;
   const y=new Uint8Array(len),count=makeCounter(A,k);let done=false;
   for(let t=0;t<len;t++){
    if(t>=k){let v=E[t-k];for(const j of taps)v^=y[t-j];y[t]=v;}
    if(t>=b&&count(t%A,y[t])>=cap-1){b=t+1;succ++;done=true;break;}
   }
   stop=!done;
  }
  for(const r of stats){
   if(i+r.T>=p.length)continue;r.starts++;
   let eligible=true;for(let j=i+1;j<=i+r.T;j++)if((p[j]-p[j-1])/2>B)eligible=false;
   if(eligible)r.actual++;
   if(succ>=r.T){r.cert++;if(eligible)r.both++;if(r.first===null)r.first=p[i];}
   else r.lastMiss=p[i];
  }
 }
 return stats;
}

console.log(census());
```
