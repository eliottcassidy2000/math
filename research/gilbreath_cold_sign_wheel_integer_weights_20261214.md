# Integer weights narrow cold-sign growth on the wheel through 11

The [120-step transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) gave base 1.25, and the [640-step certificate](https://github.com/eliottcassidy2000/math/blob/a9195a12f84b5133135e849cffe806667901d33f/research/gilbreath_cold_sign_wheel_entropy_two_sided_rational_20261214.md) gave bounds 1.222 and 1.232 for the finite wheel. Integer vertex weights improve both without increasing the wheel or rounding an eigenvalue:
```
1.228 ≤ finite-wheel growth base ≤ 1.230.
```
More explicitly, on the 230,400 marked residue-pair states, the maximum number of length-j cold continuations lies between (307/250)^j and 2280(123/100)^j. Therefore the number of sign words of length j arising on actual primes with all labels above 11 is at most 230400·2280(123/100)^j. The lower bound is on the finite wheel, not on available prime patterns or their frequency.

Let A be the nonnegative transfer matrix for (a,b) ↦ (b,2b−a±2) modulo 1155, taking only units. A column of ones read by A^j counts continuations, as each sign gives at most one outgoing edge. The certificate is two integer functions:

- **Upper weight:** 1≤u≤2280 and 100 A u ≤ 123 u.
- **Lower weight:** 0≤v≤100000, with 9,508 nonzero entries and max v=100000, and 250 A v ≥ 307 v.

Iterate the inequalities and compare u and v with the all-one vector. At a state attaining max v, the lower bound holds for every j. This is a one-step certificate at each vertex, rather than submultiplicativity on a long block. The integer proof does not require an irreducible transfer, an assumption about real primes, or a numerical tolerance. The radius can also be read through this simple pricing law: a unit of value on a state must pay for both allowed next signs, when there are two.

The [trimmed wheel through 13](https://github.com/eliottcassidy2000/math/blob/5c550e3ce45f3c4a40b02da22de514144b7e0391/research/nemenyi_gilbreath_trimmed_cold_sign_wheel_13_20261214.md) can only further reduce the set of actual sign words; its short row-sum certificate had bound 1.234. The lower weight here shows a structural limit of the smaller wheel: no proof relying only on its allowed transitions can bring the base below 1.228. The [averaged singular-series calculation](https://github.com/eliottcassidy2000/math/blob/038db7bb4ec1e63fc83f69ddb8535a63ae6740c7/research/weil_gilbreath_exact_cold_word_averaged_singular_series_20261214.md) needs the starting phase as well as the word. This result does not improve its sieve estimates merely by replacing the word count, and does not give a maximum cold length or a prime-2 wall bound.

## Exact replay

The discovery step raises an upper weight (or lowers a lower weight) only when its current one-step inequality fails. It scans the vertices in a fixed order, using the already-updated weights. The endpoint is verified in a separate pass. All values used in products are well below the exact-integer limit of JavaScript numbers.

```js
const assert=x=>{if(!x)throw Error("certificate failed");};
const W=1155, gcd=(a,b)=>b?gcd(b,a%b):a, R=[];
const ix=new Int32Array(W).fill(-1);
for(let i=0;i<W;i++)if(gcd(i,W)===1){ix[i]=R.length+1;R.push(i);}
const N=R.length, A=new Uint32Array(2*(N*N+1));
assert(N===480);
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<2;k++){
 const t=ix[(2*R[j]-R[i]+(k?2:-2)+2*W)%W];
 if(t>=1)A[2*(i*N+j+1)+k]=j*N+t;
}
function weight(upper,n,d,initial,limit){
 const len=A.length/2,w=new Uint32Array(len).fill(initial);w[0]=0;
 let round=0;
 for(;round<=limit;round++){
  let changes=0;
  for(let i=1;i<len;i++){
   const c=d*(w[A[2*i]]+w[A[2*i+1]]), q=n*w[i];
   if(upper?c>q:c<q){
     assert(Number.isSafeInteger(c)&&c<2**32);
     w[i]=Math.floor((upper?c+n-1:c)/n);changes++;
   }
  }
  if(!changes)break;
 }
 assert(round<=limit);
 let max=0,pos=0;
 for(let i=1;i<len;i++){
  const c=d*(w[A[2*i]]+w[A[2*i+1]]),q=n*w[i];
  assert(upper?c<=q&&w[i]>=1:c>=q);
  if(w[i])pos++;
  if(w[i]>max)max=w[i];
 }
 return [round,max,pos];
}
const upper=weight(true,123,100,1,1200);
const lower=weight(false,1228,1000,100000,1050);
assert(upper.join()==="1101,2280,230400");
assert(lower.join()==="1024,100000,9508");
console.log(upper,lower);
```

## Addendum: extend the upper bound through 13 to 1.229672

The larger synchronized graph can use a longer block without a BigInt array. At each prime, delete vertices missing an incoming or outgoing edge repeatedly, then extend the remaining labeled graph by the next prime. If a round deletes a vertex, it cannot be the middle of a surviving path with that many steps on each side. In the sequential products through 13 the depths removed at either end are at most 0,1,9,22,45. Thus any path has its core in the last graph after discarding at most 77 signs at each end. The omitted signs change only the prefactor. The final graph has 6,785,646 vertices.

With all initial counts one, 240 steps produce a largest binary64 count of about 3.542901478545635·10^21. No cancellations enter the computation. If an addition rounds down, it loses at most a relative 2^−53, so the represented count is at least (1−2^−53)^240 times the mathematical count, which is greater than (1−2^−44) times that count. Inflating by this factor and checking with integers gives a strict upper bound of 3542910000000000000000. That is less than (1229672/1000000)^240. This yields the base 1.229672 on the wheel through 13. The lower 1.228 still concerns only the smaller wheel.

```js

function local(p){
 const N=(p-1)**2,A=new Int32Array(2*N).fill(-1),m=x=>(x%p+p)%p;
 for(let i=0;i<p-1;i++)for(let j=0;j<p-1;j++)for(let k=0;k<2;k++){
  const z=m(2*(j+1)-(i+1)+(k?2:-2));if(z)A[2*(i*(p-1)+j)+k]=j*(p-1)+z-1;
 }return A;
}
function prod(a,b){const N=a.length/2,M=b.length/2,R=new Int32Array(2*N*M).fill(-1);
 for(let i=0;i<N;i++)for(let j=0;j<M;j++)for(let k=0;k<2;k++){
  const x=a[2*i+k],y=b[2*j+k];if(x>=0&&y>=0)R[2*(i*M+j)+k]=x*M+y;
 }return R;
}
function peel(a){
 const N=a.length/2,rev=new Int32Array(2*N).fill(-1),inD=new Uint8Array(N),out=new Uint8Array(N),alive=new Uint8Array(N).fill(1),Q=new Uint32Array(N),dep=new Uint16Array(N);
 for(let i=0;i<N;i++)for(let k=0;k<2;k++){const t=a[2*i+k];if(t>=0){rev[2*t+k]=i;inD[t]++;out[i]++;}}
 let w=0,H=0;
 for(let i=0;i<N;i++)if(!inD[i]||!out[i]){alive[i]=0;Q[w++]=i;dep[i]=1;}
 for(let j=0;j<w;j++){
  const i=Q[j], h=dep[i];if(h>H)H=h;
  for(let k=0;k<2;k++){
   const v=a[2*i+k],u=rev[2*i+k];
   if(v>=0&&alive[v]&&--inD[v]===0){alive[v]=0;Q[w++]=v;dep[v]=h+1;}
   if(u>=0&&alive[u]&&--out[u]===0){alive[u]=0;Q[w++]=u;dep[u]=h+1;}
  }
 }
 const ix=new Int32Array(N).fill(-1);for(let i=0,j=0;i<N;i++)if(alive[i])ix[i]=j++;
 const res=new Int32Array(2*(N-w)).fill(-1);
 for(let i=0;i<N;i++)if(alive[i])for(let k=0;k<2;k++){const v=a[2*i+k];if(v>=0)res[2*ix[i]+k]=ix[v];}
 return [res,H];
}
function calc(A,T){const N=A.length/2,C=new Uint32Array(A.length+2);for(let i=0;i<A.length;i++)C[i+2]=A[i]+1;
 let cur=new Float64Array(N+1).fill(1), nxt=new Float64Array(N+1);cur[0]=0;let r=[];
 for(let t=1;t<=T;t++){
  let M=0;for(let i=1;i<=N;i++){const h=cur[C[2*i]]+cur[C[2*i+1]];nxt[i]=h;if(h>M)M=h;}[cur,nxt]=[nxt,cur];
  if(t===240)r.push([t,M,Math.pow(M,1/t)]);
 }
 return r;
}
let a=new Int32Array([0,0]),data=[];
for(const p of [3,5,7,11,13]){
 const [B,localH]=peel(local(p)),[A,h]=peel(prod(a,B));a=A;
 const row={p,localH,h,N:a.length/2};data.push(row);console.log(row);
}
const [[t,m]]=calc(a,240);
if(data.map(x=>x.h).join()!=="0,1,9,22,45" || a.length/2!==6785646 || t!==240)throw Error("trim or horizon");
const S=1n<<44n,L=3542910000000000000000n;
if(!(BigInt(m)*S<L*(S-1n)))throw Error("floating outward enclosure");
if(!(L*1000000n**240n<1229672n**240n))throw Error("rational rate");
console.log("Certified through 13: base at most 1.229672");
```
