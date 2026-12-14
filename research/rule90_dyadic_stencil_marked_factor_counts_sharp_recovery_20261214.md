# Marked finite kernels recover dyadic stencils up to sharp thresholds

A signed dyadic stencil is the product P_W(S)=∏_{w∈W}(1−S^w), for a multiset W of powers of two at most 2^A. Its total shift is D=∑w. In characteristic two, P_W(S)=(1+S)^D, so plain Rule 90 forgets the split. A cyclic shift of length p·2^A at odd prime p, read modulo p^k with named period subgroups, gives an exact contrast. This is a finite algebraic comparison relevant to [marked arithmetic lifts](https://github.com/eliottcassidy2000/math/commit/5a6d98da8dbb4f78079d4af851171797c77ca585); it is not absolute descent, an actual-prime inequality, or an unweighted Chan–Pak certificate.

## Named period kernels and the truncation level

Put T=1+(p−1)k and c_h=#{w∈W: 2^h divides w} for 0≤h≤A. Restrict the cyclic kernel to words whose period divides p·2^h. Divide its cardinality by the corresponding cardinality at h−1, starting with the period-p count itself. The base-p log of that quotient is zero when c_h=0, and otherwise equals
```
φ(2^h) [ k + min(c_h−1,(p−1)k) ].
```
Thus marked cardinalities recover exactly min(c_h,T), and no stronger kernel read at this precision can distinguish stencils with the same capped list.

Indeed the cycle ring splits by the tame roots of unity. Over an unramified extension in a factor at a root ζ of order 2^h, use S=ζ(1+t); its wild equation is (1+t)^p−1. Each signed factor 1−S^w is a unit unless ζ^w=1, and in that case it is t times a unit since w is a unit at odd p. For c=c_h≥1, split the cokernel of t^c additively into the constants and the module O[t]/(t^(c−1),((1+t)^p−1)/t), by multiplication by t. The quotient polynomial is Eisenstein, so the ramification index is p−1 and reducing modulo p^k gives the stated length. The named period subgroup retains the factors of orders up to 2^h; the degrees of order-2^h factors sum to φ(2^h). This comparison works without individually labeling the tame roots. If c≥T the t^c operator vanishes in that factor at precision k; if c<T the exact c determines its kernel since multiplying by the remaining unit changes none of it. Finite kernels and cokernels of this square operator have equal cardinality.

## Sharp inverse thresholds, now with a prescribed number of factors

Besides total D, suppose the first r cumulative marks c_0,…,c_(r−1) are supplied as integers. In particular r=1 supplies the exact number of signed factors. For 1≤r≤A−1, reconstruction is guaranteed precisely in the range
```
D < 2^(r+1) (T+1) + 2^r.
```
If r=0 the sharp threshold is D<2T+2 (when A≥1). If r≥A, the remaining last mark is determined by D, so no ambiguity remains.

To prove the marked bound, compare two monotone capped-equivalent lists with the same D=∑_h φ(2^h)c_h. Below the stated threshold, no index h≥r+2 can differ: such a change would force one c_h≥T+1 and hence D≥2^(r+2)(T+1). A genuine difference must therefore involve both h=r and h=r+1 with opposite signs, because their positive weighted sum is fixed and the previous marks are known. Suppose c_r>c'_r while c'_(r+1)>c_(r+1). The ratio of weights is two (r≥1), so c_r≥c'_r+2. Saturation and monotonicity in the second list give c'_r≥c'_(r+1)≥T+1. All the shared preceding marks must be at least T+3, and the second list contributes at least T+1 in each of the two next positions. Their weighted total is at least 2^(r−1)(T+3)+3·2^(r−1)(T+1), the asserted threshold.

At equality, explicit aliases are
```
two copies of 2^(r−1) and T+1 copies of 2^(r+1)
versus three copies of 2^r and T copies of 2^(r+1).
```
They have exactly the same number of factors, same initial r marks, same total D, and identical named kernels at this precision. Appending common unit shifts gives ambiguities at all larger totals without uncapping the already saturated factors. For r=0, a first unequal mark and a later difference in the other direction force two saturated positions each at least T+1 in one list, thus D≥2T+2; two ones plus T twos versus T+1 twos attains it. Adding a shared one extends that alias too.

For p=3, k=1 the factor count changes the first ambiguity from D=8 to **D=18**: (1,1,4,4,4,4) and (2,2,2,4,4,4) each have six factors. Their two low cyclotomic factors saturate in both lists, and the order-four factors saturate or match exactly as the formula prescribes.

## Why taking the inverse-limit kernel alone loses the mark

Over Z_p, the finite cyclic spectrum over Q_p has simple roots, and the integral kernel only records *which* tame factors occur, not their multiplicities or the finite torsion at those factors. For the free lattice L of the cycle the reduction sequence is
```
0 → ker(P)/p^k ker(P) → ker(P mod p^k) → (coker P)[p^k] → 0.
```
Reduction from precision k+1 to k on the right is multiplication by p: represent the connecting class by P(x)/p^k. Bounded torsion disappears in the inverse limit. The integral cokernel (or the named finite kernels with their precision and comparison maps) retains what the bare final kernel forgets. This is an exact test of an integral comparison object, not a proposed construction over Spec Z.

## Finite elimination replay

```js
// Marked dyadic-stencil kernel counts by finite integer elimination.
const phi=h=>h<2?1:2**(h-1), pow=(p,k)=>p**k;
function logkernel(W,p,k,N){
 const Q=pow(p,k), mod=x=>(x%Q+Q)%Q;
 const v=x=>{if(!x)return k;let t=0;for(;x%p===0;t++)x/=p;return t;};
 let A=Array(N).fill(0);A[0]=1;
 for(const w of W) A=A.map((a,j)=>mod(a-A[(j-w%N+N)%N]));
 const M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>A[(i-j+N)%N]));
 let z=0;
 for(let i=0;i<N;i++){
  let x=i,y=i;
  for(let a=i;a<N;a++)for(let b=i;b<N;b++)if(v(M[a][b])<v(M[x][y])){x=a;y=b;}
  [M[i],M[x]]=[M[x],M[i]];
  for(let j=i;j<N;j++)[M[j][i],M[j][y]]=[M[j][y],M[j][i]];
  const a=v(M[i][i]);z+=a;if(a===k)continue;
  const d=pow(p,a), m=Q/d,u=M[i][i]/d;let t=1;while(u*t%m!==1)t++;
  for(let j=i+1;j<N;j++){let c=(M[j][i]/d*t)%m;for(let b=i;b<N;b++)M[j][b]=mod(M[j][b]-c*M[i][b]);}
 }
 return z;
}
function predict(W,p,k,h){
 let s=0;for(let j=0;j<=h;j++){const c=W.filter(w=>w%(2**j)===0).length;if(c)s+=phi(j)*(k+Math.min(c-1,(p-1)*k));}
 return s;
}
const rep=(x,n)=>Array(n).fill(x);
for(const p of [3,5,7])for(const k of [1,2])for(let j=0;j<=2;j++){
 const T=1+(p-1)*k;
 const A=j===0?[1,1,...rep(2,T)]:[...rep(2**(j-1),2),...rep(2**(j+1),T+1)];
 const B=j===0?rep(2,T+1):[...rep(2**j,3),...rep(2**(j+1),T)];
 const D=A.reduce((a,b)=>a+b,0);
 if(D!==B.reduce((a,b)=>a+b,0)||D!==(j===0?2*T+2:2**(j+1)*(T+1)+2**j))throw Error('threshold');
 if(j&&A.length!==B.length)throw Error('factor count mark');
 for(let h=0;h<=j+1;h++){
  const U=logkernel(A,p,k,p*2**h),V=logkernel(B,p,k,p*2**h);
  if(U!==V||U!==predict(A,p,k,h)||V!==predict(B,p,k,h))throw Error('kernel cardinality');
 }
}
console.log('18 sharp marked aliases certified on every named period');

```
