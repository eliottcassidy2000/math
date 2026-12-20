# A single raised gap cap has its own Gilbreath staircase budget

The [adaptive integer-debt staircase](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md) need not assume one height cap for the entire continuation. Give append t its own cap H_t. At the start of that update, set the incoming interval to [1,H_t], and carry forward the previous driver intervals exactly as in the proof. The Pascal phase bank is unchanged: it allows all past parities regardless of their caps. Thus both the integer interval propagation and the binary tail argument are valid without a global cap. A large jump may raise later driver bounds even if those future inputs have small caps; the procedure correctly carries that debt rather than forgetting it.

This is useful precisely where [the wheel through 199 forces a cap violation](https://github.com/eliottcassidy2000/math/blob/1897683d93a7f1c307d7615926f8ddab97a5341b/research/euler-gilbreath-wheel137-197-live-band-boundary.md). After the actual prefix ending at 99,991, allow *the seventh gap* to be any positive half-gap through **51**, with all other half-gaps at most 16. Every such continuation of length **64** keeps the wall at 1. If one only wants **32** appends, the seventh can be as large as **149**. If one wants **100**, it may be up to **20**, which includes the actual seventh half-gap 17. Thus the method handles the forced exceptional gap uniformly without assuming it away or needing to know its exact value.

Illustrative thresholds (largest exceptional cap certified by *this* method; monotone in that cap):
```
exceptional append #   horizon 16   32   64  100  108
1                            276  125   48   20   16
7                            429  149   51   20   16
21                             -  307   62   21   16
51                             -    -  171   25   16
101                            -    -    -    -   18
```
For example at the seventh append an exceptional cap of 64 still gives 56 steps, 128 gives 35, and 1,024 gives 10. These are finite sufficient certificates, not best possible horizons for the actual prime edge. Monotonicity follows by induction: decreasing any cap gives nested driver intervals, hence cannot enlarge the feed's upper bound, and the same or an earlier band endpoint suffices. Previously existing binary tails may start earlier; applying the one-gate bound up to the former binary start stays valid, so comparing policies on the same starts also proves retention of the larger-cap certificate. The code tests a threshold and the integer immediately above it rather than assuming any larger cap fails mathematically.

Replay at the actual seed:
```js
function bank(t){
 let w=1;while(w<t)w*=2;
 const levels=[];for(let n=w,k=t;;n/=2){
  levels.push([new Int32Array(n),new Int32Array(n),k]);
  if(n===1)break;if(k>n/2)k-=n/2;
 }
 return (i,bit)=>{
  i&=w-1;levels[0][1-bit][i]++;
  for(let z=0;z<levels.length-1;z++){
   const [a,b,k]=levels[z],[c,d]=levels[z+1],h=a.length/2;i%=h;
   if(k<=h){c[i]=a[i]+a[i+h];d[i]=b[i]+b[i+h];}
   else{c[i]=Math.min(a[i]+a[i+h],b[i]+b[i+h]);d[i]=Math.min(a[i]+b[i+h],b[i]+a[i+h]);}
  }
  const [a,b,k]=levels.at(-1);return k?Math.min(a[0],b[0]):a[0];
 };
}

function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}
function polar(c0,c1,t){let w=c0.length;if(!t)return c0.reduce((a,b)=>a+b,0);if(t===w)return c0.reduce((a,b,j)=>a+Math.min(b,c1[j]),0);
 const n=w/2,a=new Int32Array(n),b=new Int32Array(n);
 for(let i=0;i<n;i++){if(t<=n){a[i]=c0[i]+c0[i+n];b[i]=c1[i]+c1[i+n];}
 else {a[i]=Math.min(c0[i]+c0[i+n],c1[i]+c1[i+n]);b[i]=Math.min(c0[i]+c1[i+n],c1[i]+c0[i+n]);}}
 return polar(a,b,t<=n?t:t-n);
}

function hybrid(A,H){
 const L=A.length;let lo=Uint16Array.from(A),hi=Uint16Array.from(A),V=Uint8Array.from(A,a=>a&1),bands=[];
 for(let t=0;t<L;t++){
  let j=0;for(let i=0;i<L;i++)if(hi[i]>1)j=i+1;
  let low=1,up=typeof H==='function'?H(t):H;
  let lnext=new Uint16Array(L),hnext=new Uint16Array(L);
  for(let i=0;i<j;i++){
   lnext[i]=low;hnext[i]=up;let a=lo[i],b=hi[i];
   [low,up]=[Math.max(0,a-up,low-b),Math.max(up-a,b-low)]
  }
  if(up<=1){bands.push([j,j,up]);}
  else{
   let w=1;while(w<t)w*=2;const read=bank(t),start=j,need=up-1;let cur=0;
   for(;j<L;j++){
    lnext[j]=0;hnext[j]=Math.max(1,up-cur);
    cur=read(j,V[j]);
    if(cur>=need){j++;break;}
   }
   if(cur<need)return {h:bands.length,bands};
   bands.push([start,j,up]);
  }
  for(let i=j;i<L;i++)hnext[i]=1;
  lo=lnext;hi=hnext;let z=0;for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
 return {h:bands.length,bands};
}

const [p,A]=diagonal(100000);
if(p!==99991)throw Error("seed");
for(const [i,K,H] of [[0,16,276],[0,32,125],[0,64,48],[0,100,20],[0,108,16],
 [6,16,429],[6,32,149],[6,64,51],[6,100,20],[6,108,16],
 [20,32,307],[20,64,62],[20,100,21],[20,108,16],
 [50,64,171],[50,100,25],[50,108,16],[100,108,18]]){
 const h=H=>hybrid(A,t=>t===i?H:16).h;
 if(h(H)<K||h(H+1)>=K)throw Error([i,K,H]);
}
```

The reusable change is a marked exception budget, not an average cap: the seventh gap spends one larger allowance, and the subsequent bands pay the resulting integer debt. This gives a bound for more actual-looking continuations than a single cap but supplies no unconditional infinite pattern of admissible caps.
