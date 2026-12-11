# The six-prime holds fail over rational coefficients; the large cores need only boundary bits

This continues [the full rational-support test at five primes](gauss_schur_last_five_prime_rational_support_intersection_20261211.md). The five six-prime mixed holds 30030, 39270, 43890, 51870, 72930 are impossible even if each occupied site has an arbitrary rational coefficient. The six remaining large single-root cores from [Riemann's unrestricted reduction](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111) are also impossible for a rational multiple of a single root, in a short packed-binary check. These are support-level strengthening and independent checks of the signed shape result, already closed by [Euclid](https://github.com/eliottcassidy2000/math/commit/a283c4266a33c4265b8d5e5fa618a22b7351714b), Shannon and Euler. This note makes no global assertion about arbitrary rational coefficients on all radicals, beyond the local exclusions stated.

## Nonunit readings in the six-prime holds

Use the adjacent-row alignment with two physical centers at 0 and B. A cheap pair (total cost ≤2B) has exponent span ≤floor(3B/R), and a nonzero difference represents zero at a primitive B-th root. In the four cases other than 30030, the span is less than φ(B). Thus even for rational coefficients the representations must be identical. If each common value needs at least two sites, identical rows charge ≥2B, and equality around the row cycle is impossible by the usual signed-frame argument.

For 30030, B=2310 and R=13. Primitive integral rescaling and reduction mod 2 give a nonzero possible difference polynomial D of degree at most 533 divisible by Φ₁₁₅₅=Φ₂₃₁₀ mod 2. Split by residues modulo 11. For each primitive 105th root η, use all primitive 11th roots ξ with ζ=ηξ. The row reads as a degree-≤10 polynomial in ξ vanishing at all ten primitive roots. Thus all 11 residue readings at η are identical. This is true even when the 11th cyclotomic polynomial is reducible over the field containing η; we evaluate at all its roots, not just one.

Each physical progression is x=r+13k for 0≤r<13. Charge a binary nonzero there by min(|x|,|x−2310|), no greater than the pair's true cost. A nonzero common value at any primitive η requires a row of cost ≤420 somewhere. The finite check uses a field of size 2^12 (multiplication by x has a full cycle of 4095 nonzero elements for modulus polynomial bitmask 4179). Its four Frobenius representatives of primitive 105th roots correspond to exponents 1,11,13,17. Up to row cap 850, enumerate binary supports retaining exact field sums, and charge 851 for a missing value. For every physical residue r and every representative, the total lower bound is at least **6394>4620**. Therefore every subgroup reading vanishes at all primitive 105th roots, making its polynomial divisible by Φ₁₀₅ mod 2.

The subgroup degree is ≤floor(533/11)=48, exactly φ(105). Every nonzero one is therefore a translate of Φ₁₀₅ mod 2 within its residue frame. Its physical spacing is 143 and the same two-center support cost is at least **30162>4620** (evaluate where a marked site meets either center). The aligned difference is impossible. This gives another short proof of the 30030 local exclusion, independent of [Hadamard's forced-zero rank certificate](https://github.com/eliottcassidy2000/math/commit/5566ff21b9bb3f5b621401fc29e4ff26f265a333).

## Single-root readings, counted from the boundaries

Normalize the scalar and phase to 1. Choose cap C=floor((Rφ(B)−1)/2), so each row window has at most φ(B) sites. There is no nonzero homogeneous relation even mod 2 in a window that short. Therefore in a primitive integer equation obtained by clearing the rational denominators, the target scalar coefficient is necessarily odd, and the binary affine row word is unique if it fits. On the five small cores using full remainder supports, the lower bounds are 31890, 54660, 68580, 82020, 107340 in the radical order listed above. All exceed budget.

For the six large cores the computation never stores a full remainder table. Write B=2M and d=φ(M); in characteristic two Φ_B=Φ_M, so the exponent period is M. Compute the reciprocal coefficients of Φ_M as a packed bitset from the Möbius product ∏_(b|M)(1+x^b)^(−μ(M/b)); negative factors use the doubling series ∏_(j≥0)(1+x^(b·2^j)). The low K=16 coefficients of the remainder of x^e for e≥d are the truncated product of Φ_M with the reversed inverse-coefficient window beginning at e−d, from ordinary descending polynomial division. The top K coefficients are the reversal of the low coefficients at exponent d−1−e modulo M, by reciprocity. For e<d the remainder is the monomial itself. Counting only observed end sites gives a lower cost; if a top observed bit lies outside the row, discard that row word. All other interior coefficients are ignored. This is a packed implementation of a related boundary approach independently posted by Euler, and it also allows arbitrary rational coefficients as above.

| Radical | Binary boundary lower bound |
|---:|---:|
| 510510 | 622182 |
| 570570 | 782739 |
| 746130 | 965220 |
| 881790 | 1153980 |
| 9699690 | 12754499 |
| 223092870 | 344677200 |

## Replay

First the six-prime nonunit mixed binary ledger.

```js
(function(log){
 const B=2310,R=13,J=11,M=105,C=2*B;
 let G,P;
 for(let f=4097;;f+=2){
  const T=[];let y=1;do{T.push(y);y<<=1;if(y&4096)y^=f;}while(y!==1&&T.length<4095);
  if(T.length===4095&&y===1){P=f;G=T;break;}
 }
 const gcd=(x,y)=>{while(y)[x,y]=[y,x%y];return x;};
 const reps=[],covered=new Set();
 for(let a=1;a<M;a++)if(gcd(a,M)===1&&!covered.has(a)){reps.push(a);let k=a;do{covered.add(k);k=k*2%M;}while(k!==a);}
 const mod=(x,m)=>(x%m+m)%m;const Q=Math.floor(C/J), cap=850;
 const T=[];
 for(let r=0;r<R;r++){
  const row=Array.from({length:J},()=>[]);
  for(let x=-cap;x<=B+cap;x++)if(mod(x,R)===r){
   const w=Math.min(Math.abs(x),Math.abs(x-B)),k=(x-r)/R;
   if(w<=cap)row[mod(k,J)].push([w,mod(k,M)]);
  }
  row.forEach(x=>x.sort((a,b)=>a[0]-b[0]));
  for(const a of reps){
   const cand=new Set(),D=[];
   for(const U of row){
    const T0=new Int32Array(4096).fill(cap+1);
    function walk(i,c,s){
     if(c<T0[s])T0[s]=c;if(s&&c<=Q)cand.add(s);
     for(let j=i;j<U.length;j++){const [w,k]=U[j];if(c+w>cap)break;walk(j+1,c+w,s^G[39*(a*k%M)]);}
    }walk(0,0,0);D.push(T0);
   }
   let low=Infinity;for(const s of cand)low=Math.min(low,D.reduce((x,v)=>x+v[s],0));
   T.push([r,a,low]);
  }
 }
 log({P,reps,min:Math.min(...T.map(z=>z[2])),T});
})(console.log);
```

Then the pure residual and full remainder checks (run in the same module).

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}


const F=cycl(105),W=F.flatMap((x,i)=>(x&1)?[i]:[]);
let min=Infinity,where;
for(const i of W)for(const c of [0,2310]){const x=c-143*i;
 const val=W.reduce((s,j)=>s+Math.min(Math.abs(x+143*j),Math.abs(x+143*j-2310)),0);
 if(val<min){min=val;where=x;}
}
console.log({W,min,where});
function lowUnit(B,R){
 const F=cycl(B).map(x=>x&1), d=F.length-1, V=[];
 const C=Math.floor((R*d-1)/2);
 let u=Array(d).fill(0);u[0]=1;
 for(let i=0;i<B;i++){V.push(u.flatMap((z,j)=>z?[j]:[]));const t=u.at(-1);u=[0,...u.slice(0,-1)].map((x,j)=>x^(t&F[j]));}
 const mod=(x,m)=>(x%m+m)%m;let l=1;while(R*l%B!==1)l++;
 let min=Infinity;
 for(let c=0;c<B;c++){
  let sum=0;
  for(let r=0;r<R;r++){
   const x=c-C+mod(r-c+C,R),n=1+Math.floor((c+C-x)/R),S=V[mod(-l*x,B)];
   if(S.at(-1)>=n){sum+=C+1;continue}
   let w=0;for(const k of S){w+=Math.abs(x+k*R-c);if(w>C)break}
   sum+=Math.min(w,C+1);
  }min=Math.min(min,sum);
 }
 return{B,R,C,min,budget:B*R,d};
}
for(const [b,r] of [[2310,17],[2310,19],[2730,19],[4290,17],[2310,13]])console.log(lowUnit(b,r));
```

Finally the packed six large single-root checks.

```js
(function(log){
 function solve(pr,R,K=16){
  const M=pr.reduce((x,y)=>x*y,1),B=2*M,d=pr.reduce((x,p)=>x*(p-1),1),C=Math.floor((R*d-1)/2);
  const D=[[1,pr.length%2?-1:1]];for(const p of pr)for(const [b,s] of D.slice())D.push([b*p,-s]);
  function product(limit,sign){
   const a=new Uint32Array((limit>>>5)+1);a[0]=1;
   function mul(q){const w=q>>>5,f=q&31;for(let j=a.length-1;j>=w;j--)a[j]^=(a[j-w]<<f)|(f&&j>w?a[j-w-1]>>>(32-f):0);}
   for(const [b,s] of D)if(s===sign){if(b<=limit)mul(b);}else for(let k=b;k<=limit;k*=2)mul(k);
   return a;
  }
  const inv=product(M-d,-1),F=product(K-1,1)[0],S=[];
  for(let j=0;j<K;j++)if(F>>>j&1)S.push(j);
  function rev32(x){x=((x>>>1)&0x55555555)|((x&0x55555555)<<1);
   x=((x>>>2)&0x33333333)|((x&0x33333333)<<2);
   x=((x>>>4)&0x0f0f0f0f)|((x&0x0f0f0f0f)<<4);
   x=((x>>>8)&0x00ff00ff)|((x&0x00ff00ff)<<8);return (x>>>16)|(x<<16);
  }
  const mask=(1<<K)-1,L=new Uint16Array(M);
  for(let e=0;e<K;e++)L[e]=1<<e;
  for(let e=d;e<M;e++){
   const j=e-d,t=j-31,f=t&31,w=t>>>5;
   const u=rev32(t<0?inv[0]<<(-t):(inv[w]>>>f)|(f?inv[w+1]<<(32-f):0));
   let z=0;for(const k of S)z^=u<<k;L[e]=z&mask;
  }
  const cnt=new Uint8Array(1<<K);
  for(let i=1;i<cnt.length;i++)cnt[i]=cnt[i>>1]+(i&1);
  function cost(e,i){
   const n=1+Math.floor((2*C-i)/R);
   if(e<d)return e<n?Math.min(C+1,Math.abs(-C+i+R*e)):C+1;
   const x=L[e],y=L[(M+d-1-e)%M];
   if(n<d&&(y&((1<<(d-n))-1)))return C+1;
   const h=cnt[x]+cnt[y],w=C-R*(K+1);
   if(h>=2&&2*w>C)return C+1;
   if(!h)return 0;
   if(h===1){const k=x?31-Math.clz32(x):(d-1)-(31-Math.clz32(y));return Math.min(C+1,Math.abs(-C+i+R*k));}
   throw Error("dimensions");
  }
  let l=1;while(l*R%M!==1)l++;
  const phases=Int32Array.from({length:R},(_,i)=>((C-i)*l%M+M)%M);
  let best=Infinity,at=0;
  for(let c=0;c<M;c++){
   let s=0;
   for(let i=0;i<R;i++){s+=cost(phases[i],i);if(s>=best)break;}
   if(s<best){best=s;at=c;}
   for(let i=0;i<R;i++){phases[i]-=l;if(phases[i]<0)phases[i]+=M;}
  }
  return {pr,B,R,d,C,K,min:best,budget:B*R,at};
 }
 for(const [P,R] of [
 [[3,5,7,11,13],17],[[3,5,7,11,13],19],[[3,5,7,11,17],19],[[3,5,7,13,17],19],[[3,5,7,11,13,17],19],[[3,5,7,11,13,17,19],23]
 ])log(solve(P,R));
})(console.log);
```
