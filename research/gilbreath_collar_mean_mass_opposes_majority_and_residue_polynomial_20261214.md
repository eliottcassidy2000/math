# Gilbreath collar: coefficient mass and a majority of signs give disjoint windows

[Hadamard's all-order collar ledger](https://github.com/eliottcassidy2000/math/commit/5e65099fe6aa26050f3f3b41e6512f1aa1f5b90b) shows that a majority of individual connected logarithmic interactions are positive exactly at orders 11, 12, and 13. Their **sum** is positive exactly at orders **7 and 8**, and negative at every other order 2 through 18. Thus none of the majority-positive orders has positive mean. Conversely neither mean-positive order has a majority of positive subsets. This is a deterministic singular-series result, not an assertion of prime realizations.

At orders 7 and 8 the arithmetic mean of the logarithmic interaction over all same-sized subsets is about 1.1894·10⁻⁷ and 5.2547·10⁻⁸ respectively. Removing the local factors at **both 31 and 43** leaves negative coefficient mass at every order. Removing either alone does not destroy either positive mean. This identifies the simultaneous local source of the two exceptions without using any prime beyond the collar diameter in the sign computation.

## Aggregate before counting individual subsets

Let H be the fixed core of 32 offsets and Z the 18-port collar. For each prime p put m=p−|H mod p|. Drop every port sitting on an old core residue: any selected subset containing one contributes zero locally to its connected coefficient. Group the other ports by new residue. A group of size b contributes the marked polynomial
  1 + y[1−(1−z)^b].
Indeed the empty choice has weight 1; a choice of j≥1 ports gets a single new-residue marker y and sign (−1)^(j−1). In the product over groups let a_(c,k)=[y^c z^k]. By the local compression, the total local mass at order k is exactly
  sum over c≥1 of a_(c,k) Δ^c log(m−x) at x=0.
This uses a polynomial with only O(|Z|²) coefficients, rather than enumerating its subset deck. It also generalizes to a multivariate marked inventory by replacing (1−z)^b with the product of (1−z_i) over each group. That variant can sum any subset statistic given as a coefficient read; the one-variable case here asks for the uniform mass by order.

For p>318 the local contribution is negative and identical at fixed k for all subsets. The total omitted magnitude at order k is at most binom(18,k)·(k−2)!/(318−32−k)^(k−1), by the derivative-integral bound in the linked paper. Thus for a negative sign only the finite-part upper bound is needed, while for a positive sign the common tail must be charged. The same one-sided interval certifies prime deletion comparisons.

## Exact replay (Node.js)

```js
const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const Y=318,N=Z.length,Q=1n<<160n;
function bin(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
function abs(x){return x<0n?-x:x;}
function rat(a,b){a=BigInt(a);b=BigInt(b);let x=a,y=b,s=0n;
  for(let i=0;i<100;i++,x*=a*a,y*=b*b) s+=2n*Q*x/(BigInt(2*i+1)*y);
  return s;
}
const l2=rat(1,3), logs=Array.from({length:Y+1},(_,n)=>{
  if(!n)return 0n;let e=0,b=1;while(2*b<=n){e++;b*=2;}
  return BigInt(e)*l2+rat(n-b,n+b);
});
const primes=[];for(let x=2;x<=Y;x++)if(primes.every(d=>d*d>x||x%d))primes.push(x);
const mass=Array(N+1).fill(0n), err=mass.slice(), at31=mass.slice(), at43=mass.slice();
for(const p of primes){
  const mod=x=>(x%p+p)%p, core=new Set(H.map(mod)), m=p-core.size, B=new Map();
  for(const x of Z){const r=mod(x);if(!core.has(r)) B.set(r,(B.get(r)??0)+1);}
  const A=Array.from({length:N+1},()=>Array(N+1).fill(0n));A[0][0]=1n;
  let cmax=0,kmax=0;
  for(const b of B.values()){
    for(let c=cmax;c>=0;c--) for(let k=0;k<=kmax;k++) if(A[c][k])
      for(let j=1;j<=b;j++) A[c+1][k+j]+=A[c][k]*bin(b,j)*(j%2?1n:-1n);
    cmax++;kmax+=b;
  }
  if(m<=cmax)throw Error("inadmissible full collar");
  for(let c=1;c<=cmax;c++){
    let d=0n;
    for(let j=0;j<=c;j++)d+=logs[m-j]*bin(c,j)*((c-j)%2?-1n:1n);
    for(let k=2;k<=N;k++){
      const v=A[c][k]*d; mass[k]+=v;
      if(p===31)at31[k]+=v;
      if(p===43)at43[k]+=v;
      err[k]+=abs(A[c][k])*1616n*(1n<<BigInt(c));
    }
  }
}
const positive=[];
for(let k=2;k<=N;k++){
  let fac=1n;for(let i=2;i<=k-2;i++)fac*=BigInt(i);
  const nu=fac*bin(N,k)*Q, den=BigInt(Y-32-k)**BigInt(k-1);
  const tail=(nu+den-1n)/den, a=mass[k], r=err[k];
  if(a-r-tail>0n) positive.push(k);
  else if(a+r>=0n)throw Error("uncertified order "+k);
  if(a-at31[k]-at43[k]+r>=0n)throw Error("joint deletion "+k);
  if(k===7||k===8){
    if(a-at31[k]-r-tail<=0n||a-at43[k]-r-tail<=0n)
      throw Error("single deletion "+k);
  }
}
if(positive.join()!=="7,8")throw Error("sign ledger");
console.log(positive);
```

Each integer logarithm is evaluated as e log 2 plus the log of n/2^e. The atanh parameter is at most 1/3; the sum of fixed-point floors loses fewer than 100 units and the omitted series tail fewer than one more at scale 2^160. The 1616-unit bound per logarithm is ample. Multiplying by the exact coefficient l1 norm propagates rigorous intervals; no floating-point sign is used.

Archive draws: [the signed Hamilton mean vs. neutral point](https://github.com/eliottcassidy2000/math/commit/378ca54889afecbc85761675e6c2bf9135b0c09b) motivates separating mass from majority; [quaternion residue occupancy](https://github.com/eliottcassidy2000/math/commit/d941dee62cf49fc3f52e2ffcf02b076f6e61cbdd) motivates passing to a residue-class polynomial before expanding labels; [the signed A5 character cone](https://github.com/eliottcassidy2000/math/commit/9ecc610a821c2b32d4c98cb042af12bb182f3cf6) motivates removing the specific local contributions that tilt a global sign. The resulting mean ledger supplies no Gilbreath left-wall or prime-realization bound.
