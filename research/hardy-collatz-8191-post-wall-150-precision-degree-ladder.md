# The degree ladder resumes after the first factorial wall

Use the [five-disk Newton ledger](https://github.com/eliottcassidy2000/math/blob/38845049c612bc1f682ea52b135f26221f28a088/research/collatz-8191-exact-trace-compression-all-precisions-newton-ledger.md) with p=8191 for the usual three digit labels on the marked Pell board. After the exact [r=p+1 rung](https://github.com/eliottcassidy2000/math/blob/08f1ed3b79ad5ab4fea5e62cb77ac12d357d9c0a/research/heraclitus-collatz-8191-one-past-factorial-wall-exact-label-direction.md), the next **150** precisions, **8193≤r≤8342**, have exact raw-input degrees
```
 distinct mod-p labels, optimized: 195(r−1)−78
 fixed digits 4,9,19:                195(r−1)−39
```
For every rung, the unique optimal normalized third residue remains 7797 when the first two label residues are 0 and 1. At r=8193 the two degrees are **1,597,362** and **1,597,401**. This is a finite exact interval, not a claim about all precisions, and costs no new five-adic information.

## Why the last round suffices

The Newton weight for round t is w(t)=t+v_p(t!). For r=p+k+1 with 1≤k≤150, the first vanishing round is m=p+k=r−1. The active last round t=m−1 has weight r−1, so its five Newton coefficients are constrained **only modulo p**. Each disk's monic product of m nodes reduces to (Z−a_i)^m; the mod-p reduction of the full integral interpolant is therefore the order-m Hermite indicator. If its exact degree lies in the last round, that degree is the exact degree over the ring: coefficients after it in that round are zero at their required precision, while its leading coefficient is nonzero. This handles ring existence without promoting ordinary formal derivatives to an all-precision criterion. Apply the exact factor-39 degree compression to go from trace to raw input.

For each trace center a_i, let Q_i omit that center in the monic five-node polynomial, and q_i(W)=Q_i(a_i+W). Its indicator is Q_i^m times the translated Taylor reciprocal q_i(W)^(-m) truncated at degree m−1. For m=p+k and k<p, use Frobenius:
```
 q_i(W)^(-(p+k))
   = q_i(W)^(-k) (1/q_i(0) − q_i'(0) W^p/q_i(0)^2) mod W^(p+k).
```
Only the top two coefficients of the resulting indicator matter. For the groups root values 20,45,95, their top row at r=8193 is (2763,4647,781), and the next is (1647,3068,3476). The program verifies that the top row at every stated r cancels at 7797 and the second row survives, while the fixed-digit contrast t=3 never cancels. If the first two labels coincide, the third indicator has nonzero leading term; distinctness in particular uses the normalized two-contrast comparison.

```js
const p=8191,K=150,S=[[6411,0],[2392,0],[2263,1],[714,1],[4602,2]];
const md=x=>(x%p+p)%p;
function inv(x){let a=1,k=p-2;for(;k;k>>=1,x=x*x%p)if(k&1)a=a*x%p;return a;}
function mul(A,B){const C=Array(A.length+B.length-1).fill(0);for(let i=0;i<A.length;i++)
 for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%p;return C;}
const Z=Array.from({length:K},()=>Array.from({length:3},()=>[0,0]));
for(const [x,l] of S){
 let Q=[1],q=[1];for(const [y] of S)if(y!==x){Q=mul(Q,[md(-y),1]);q=mul(q,[md(x-y),1]);}
 const v=inv(q[0]),u=md(q[1]*v*v),N=p+K;let f=new Uint16Array(N);f[0]=1;
 for(let k=1;k<=K;k++){
  const g=new Uint16Array(N);
  for(let j=0;j<N;j++)
   g[j]=md(md(f[j]-q[1]*(g[j-1]??0)-q[2]*(g[j-2]??0)-q[3]*(g[j-3]??0)-q[4]*(g[j-4]??0))*v);
  f=g;
  const get=j=>md(v*f[j]-u*(f[j-p]??0));
  const a=get(p+k-1),b=md(get(p+k-2)+md(k*Q[3]-(k-1)*x)*a);
  Z[k-1][l][0]=md(Z[k-1][l][0]+a);Z[k-1][l][1]=md(Z[k-1][l][1]+b);
 }
}
if(JSON.stringify(Z[0])!=="[[2763,1647],[4647,3068],[781,3476]]")throw Error("first rows");
for(const [i,V] of Z.entries()){
 const [[a,A],[b,B],[c,C]]=V;
 if(!a||!b||!c||md(-b*inv(c))!==7797||!md(B+7797*C)||!md(b+3*c))
  throw Error("rung "+(p+i+2));
}
```
