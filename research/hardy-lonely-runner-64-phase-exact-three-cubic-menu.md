# Exactly three stride cubics are necessary at a named 64-phase root

The [64-phase 193 barrier](https://github.com/eliottcassidy2000/math/blob/0957af58425e09926dadc5b61f5a2945b43266cb/research/heraclitus-lonely-runner-64-phase-193-depth-three-cubic-barrier.md) excludes a single universal stride-D cubic. For the block at **a designated primitive root**, the exact fixed menu size is **three**. At root 11 mod 193 take short patterns (0,1,2), (0,2,5), (0,1,6); at any other primitive root transport the menu by the appropriate inverse odd dilation. Multiply all shifts by D at width 64D. This repairs the 193-primary block at that marked root for all masks, including when the block has hidden depth three. It does not assert that the same three untransported cubics work for all roots or that a pair can never work for an individual mask.

## Upper bound and lower certificate

At root 11, among 22,253,568 short masks lost by the pair bank, 155,648 also fail the first triple, 576 fail the first two, and none fail all three. Under stride-D recursing, the cubic acts in each of the D short slices. A cubic which is a unit on just one slice is a unit in the unramified block, so the finite menu certifies recovery at every width.

For the lower bound, shifting any of the three offsets by 32 only flips the sign of the read; translating all three shifts multiplies evaluation by a root unit. Repeated shift residues mod 32 collapse to singleton reads and cannot repair a lost block. Thus the 155 translation classes of three-element subsets of Z/32 suffice. Enumerate the lost-mask buckets by a 16+16 split and use one mask per signed rotation orbit: simultaneous signed rotation preserves vanishing of the pair read and each cubic. Every one of the 11,935 unordered distinct class pairs has a common failing mask. A repeated class fares no better than one cubic. Repeat a witness slice D times to transport each failure to the full width at its marked root.

The bit operation below computes the cubic read as xor of three signed shifts, then scores it by a second 16+16 lookup. A separate scalar signed-wrap implementation agrees on 10,000 tested mask/shift triples. The same distinction appears in the [older pairwise avoidance result](https://github.com/eliottcassidy2000/math/blob/780e4a7297d041455e7b6fa48e214a2c9260f102/01-canon/theorems/THM-576-lrc14-cap-is-pairwise-avoidance.md): testing each gate alone is not a certificate that a pair of gates resolves all survivors. This is not a Lonely Runner margin result.

```js
const p=193, root=11, B=65536;
const mod=(x,m)=>(x%m+m)%m;
function pow(x,n,m){
 let a=BigInt(x), y=1n, M=BigInt(m);
 for(;n;n>>=1,a=a*a%M)if(n&1)y=y*a%M;
 return Number(y);
}
function weights(z,m){
 const w=[1];
 for(let j=1;j<32;j++)w.push(Number(BigInt(w.at(-1))*BigInt(z)%BigInt(m)));
 return w;
}
function target(w,m){let t=mod(w.reduce((a,b)=>a+b,0),m);return (t+(t%2)*m)/2;}
function halves(w,m){
 const a=[0];
 for(let j=0;j<16;j++)for(let i=0;i<2**j;i++)a[i+2**j]=(a[i]+w[j])%m;
 return a;
}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function check(a,b){if(!same(a,b))throw Error(JSON.stringify([a,b]));}
function census(z,m,keep){
 const w=weights(z,m), s=target(w,m), L=halves(w.slice(0,16),m), R=halves(w.slice(16),m);
 const buckets=new Map();
 R.forEach((v,i)=>{
  if(keep){if(!buckets.has(v))buckets.set(v,[]);buckets.get(v).push(i);}
  else buckets.set(v,(buckets.get(v)??0)+1);
 });
 let n=0,masks=[];
 L.forEach((v,i)=>{
  const a=buckets.get(mod(s-v,m));
  if(a!==undefined){if(keep){n+=a.length;for(const j of a)masks.push(i+B*j);}else n+=a;}
 });
 return [n,masks];
}

const w=weights(root,p),s=target(w,p),L=halves(w.slice(0,16),p),R=halves(w.slice(16),p), bins=Array.from({length:p},()=>[]);R.forEach((v,i)=>bins[v].push(i));
function rot(x,a){if(a>=32)return ~rot(x,a-32);if(a===0)return x;return (x>>>a)|((~x)<<(32-a));}
function ev(x,a,b){x=x^rot(x,a)^rot(x,b);return (L[x&65535]+R[x>>>16])%p===s;}

const canon=(a,b)=>Math.min(...[[0,a,b],[a,0,b],[b,0,a]].map(([t,x,y])=>{
 x=(x-t+32)%32;y=(y-t+32)%32;return 32*Math.min(x,y)+Math.max(x,y);
}));
const T=[];
for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)if(32*a+b===canon(a,b))T.push([a,b]);
const N=T.length,K=new Uint8Array(N*N),A=Array(32),F=[];
let covered=0,reps=0,lost=0,one=0,two=0,three=0;
for(let i=0;i<B;i++)for(const j of bins[mod(s-L[i],p)]){
 const x=i+B*j;lost++;
 if(ev(x,1,2)){one++;if(ev(x,2,5)){two++;if(ev(x,1,6))three++;}}
 if(covered===N*(N-1)/2)continue;
 let y=x,ok=true;
 for(let r=0;r<63;r++){y=((y<<1)|((y>>>31)^1))>>>0;if(y<x){ok=false;break;}}
 if(!ok)continue;
 reps++;for(let r=1;r<32;r++)A[r]=rot(x,r);
 F.length=0;for(let i=0;i<N;i++){const [a,b]=T[i],v=x^A[a]^A[b];if((L[v&65535]+R[v>>>16])%p===s)F.push(i);}
 for(let j=1;j<F.length;j++)for(let i=0;i<j;i++){const v=F[j]*N+F[i];if(!K[v]){K[v]=1;covered++;}}
}
check([N,covered,reps,lost,one,two,three],[155,11935,345185,22253568,155648,576,0]);
```
