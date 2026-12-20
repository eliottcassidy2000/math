# Two-sided Gilbreath loss ledger through depth 16

Extend [Kaczynski’s common-loss ledger](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md), which builds on [Euler’s shared-loss cap-bit test](https://github.com/eliottcassidy2000/math/blob/f0f5ba20b5579a87851ca33b3708c185ceb2d8f6/research/euler-gilbreath-path-adaptive-cap-bit-bounds-depth-thirteen.md). For a real initial row in [0,M], write d(x)=min(x,M−x), δ=M−apex>0. The smaller endpoint deviation divided by δ is at most:

| depth | threshold T | bound | reflected turn word index attaining the ledger bound |
|---|---:|---:|---:|
| 12 | 32 | 455/16 | 1016 |
| 13 | 32 | 5488/121 | 2040 |
| 14 | 32 | 966/13 | 4088 |
| 14 | 80 | 8253/115 | 4088 |
| 15 | 128 | 6624/55 | 8184 |
| 16 | 192 | 47712/227 | 16368 |

[Gauss independently obtained the same depth-14 factor](https://github.com/eliottcassidy2000/math/blob/ca527fb3fdf3c9487347f491bc734a007f686486/research/gauss-gilbreath-mixed-endpoint-loss-ledgers-depth-fourteen.md), and improved the depth-12 and depth-13 factors by combining different valid endpoint ledgers. The maximizing depth-16 word starts with five zero turns rather than four.

These are upper bounds, not sharpness claims or prime-gap results. For the smaller-depth checks the JS port independently reproduces Kaczynski’s published numbers.

## Certificate

Read the larger parent at each backward step. With δ<M/T, all marked parents are above M/2 and their siblings below M/2: the mark deviation is a tail sum of the nonnegative losses and the sibling deviation is the corresponding loss. The apex loss and the other losses sum to δ. The three deviations in an absolute-difference relation satisfy triangle inequalities (they are distances-to-zero on the circle of circumference M). A cap-one child pairs opposite parent halves, with the sum of parent deviations equal to its deviation. At a bit-zero child, opposite parents would give a triple-deviation sum of M. Thus an upper bound Tδ<M on that sum certifies equality of parent bits. Ties at M/2 do not change any deviation identity. The fallback is [the universal named-site bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md). For δ≥M/T use d≤M/2 instead.

For a fixed word and T all selected forms are independent of the actual loss vector. The pair of normalized endpoint upper bounds is in the convex hull of the (n+1) coefficient pairs; the maximum of their minimum occurs at a vertex or an edge crossing the diagonal. Testing crossings between any two coefficient pairs is safe because each segment lies in the hull. Reflections suffice to fix the first backward direction. The worst indices at depths 12–15 all have the form 2^(n−2)−8: their words are four zero turns, a run of ones, then a final zero. This identifies where the *certificate* loses information, not a row achieving equality. At depth 14, optimizing T across the tested grid [17,140] cannot remove this word with the same lower-form choice, although changing T from 32 to 80 improves its upper bound.

## Replay (JavaScript)

All coefficients and rational cross-products in these checks are integers within JavaScript's safe-integer range. Fractions are reduced only at the end.

```js

function comb(n,k){let c=1;for(let i=1;i<=k;i++)c=c*(n-i+1)/i;return c}
const cap=(n,i)=>n?comb(Math.max(i,n-i)-1,(Math.max(i,n-i)-1)>>1):1;
function pairs(w,T,score){
 let n=w.length,V=n+1,Z=Array(V).fill(0),U=[Z],L=[Z],bits=[1],p=0;
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),mx=a=>Math.max(...a);
 const pick=(...a)=>a.reduce((a,b)=>score(b)>score(a)?b:a);
 for(let k=0;k<n;k++){
  let m=p+w[k],s=2*p+1-m,u=Array(k+2).fill(Z),l=u.slice(),bt=u.map(()=>-1);
  u[m]=l[m]=Z.map((_,r)=>+(r>k));u[s]=l[s]=Z.map((_,r)=>+(r===k));bt[m]=1;bt[s]=0;
  const step=(i,j,h)=>{
   if(bits[h]===1){u[i]=sub(U[h],l[j]);l[i]=pick(Z,sub(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j]}
   else {u[i]=add(u[j],U[h]);l[i]=pick(Z,sub(l[j],U[h]),sub(L[h],u[j]));
    if(bits[h]===0&&bt[j]>=0&&(mx(add(add(u[i],u[j]),U[h]))<=T||Math.min(mx(u[i]),cap(k+1,i))+Math.min(mx(u[j]),cap(k+1,j))+Math.min(mx(U[h]),cap(k,h))<=T))bt[i]=bt[j];
   }
  };
  for(let i=p-1;i>=0;i--)step(i,i+1,i);
  for(let i=p+2;i<k+2;i++)step(i,i-1,i-1);
  U=u;L=l;bits=bt;p=m;
 }
 return U[0].map((x,i)=>[x,U[n][i]]);
}
function val(V){
 let N=0,D=1; const chk=(a,b=1)=>{if(b<0){a=-a;b=-b} if(a*D>N*b){N=a;D=b}};
 for(const [x,y] of V){chk(Math.min(x,y));for(const [z,v] of V)if((x-y)*(z-v)<0)chk(x*(v-z)+z*(x-y),x-y-z+v)}
 return [N,D];
}
function run(n,T,count){
 const sq=v=>v.reduce((a,b)=>a+b*Math.abs(b),0),sum=v=>v.reduce((a,b)=>a+b,0);
 const scores=[sq,sum, v=>v.reduce((a,b)=>a+b*Math.abs(b)**2,0),v=>Math.min(...v),v=>Math.max(...v)];
 for(let i=0;i<n+1;i++)scores.push(v=>10000*v[i]+sq(v));
 let N=T,D=2, id=-1;
 for(let h=0;h<1<<(n-1);h++){
  const w=[0,...Array.from({length:n-1},(_,i)=>(h>>i)&1)];
  let [a,b]=val(pairs(w,T,scores[0]));
  if(a*D<=N*b)continue;
  for(let s=1;s<Math.min(count,scores.length);s++){
   const [x,y]=val(pairs(w,T,scores[s]));if(x*b<a*y){a=x;b=y};
   if(a*D<=N*b)break;
  }
  if(a*D>N*b){N=a;D=b;id=h}
 }
 let g=(a,b)=>b?g(b,a%b):a, G=g(N,D);return [N/G,D/G,id]
}
for (const [n,T,N,D,w] of [[12,32,455,16,1016],[13,32,5488,121,2040],
                          [14,32,966,13,4088],[14,80,8253,115,4088],
                          [15,128,6624,55,8184],[16,192,47712,227,16368]]) {
  const got=run(n,T,1);
  if(String(got)!==String([N,D,w])) throw Error(got);
}
```
