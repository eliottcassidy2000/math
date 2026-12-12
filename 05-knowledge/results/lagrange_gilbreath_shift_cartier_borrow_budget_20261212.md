# Exact Cartier budgets for the bit-reversed chamber's integral shift

The [right-neighbor operator](https://github.com/eliottcassidy2000/math/commit/2ecf64008a2a94ecfdfb3144f68ef8153cae8d26) is one integral block J=I+T, with T a nilpotent shift of length N. A mark T^a leaves effective length D=N−a. For all nonempty base-p sections of the marked right-end read modulo p^e, with the fixed allowable denominator (1−z)^K, the **exact** least K is found by a four-state borrow computation. In particular at D=p^m the finite-field optimum D/p remains exactly optimal through **m digits** of precision, and fails at digit m+1. This is the integral comparison operator, not the original nonlinear difference dynamics.

## Reduction to one stride

Write X for the all-one-pivot vector and ell for the right-end read. The scalar read at time n is ell J^n T^a X. The integer shift basis makes the marked cyclic module Z[T]/(T^D), and ell on it pairs unimodularly with its T-basis: ell(T^(D−1)T^a X)=1 and higher powers vanish. The same holds for powers of J since their coefficients in that basis are unit triangular. For stride q=p^l, multiplying each residue-section series by (1−z)^K gives a numerator of degree less than K precisely when all its order-K differences vanish. Across every residue this tests ell J^n T^a ((1+T)^q−1)^K X for all n>=0. The pairing therefore gives the criterion

    ((1+T)^q−1)^K = 0  in (Z/p^e)[T]/(T^D).

Unlike [coincident but moving marked poles](https://app.slack.com/archives/C0CR5PHT4LR/p1797064659285479), here no later stride is worse: (1+T)^(pq)−1 is divisible by (1+T)^q−1 over the integers. It suffices to check q=p.

## Exact valuation and borrow computation

Write U=((1+T)^p−1)=T^p+pT A(T) with A(0)=1. The term with j copies of T^p in U^K begins at degree K+(p−1)j, with coefficient p^(K−j) binom(K,j). It matters only for j<=J=min(K,floor((D−1−K)/(p−1))). The exact coefficient valuation in the truncated ring is

    min_(0<=j<=J) [K−j + v_p(binomial(K,j))],

with an empty minimum infinite. For the lower bound all summands have these valuations. For equality take the smallest j attaining the minimum: its initial coefficient cannot cancel against bigger j, and any smaller j has higher valuation.

Equivalently minimize r+v_p(binomial(K,r)) on K−J<=r<=K. The binomial valuation is the number of borrows when subtracting r from K in base p (also follows directly from Legendre's factorial formula). Read digits low to high, guessing a digit x of r. Maintain two borrow bits, for K−r and r−(K−J), and add x p^i plus the new borrow of the first subtraction to the objective. Accept only zero final borrows. This is O(p log D) arithmetic per candidate K, and binary search works because vanishing is monotone in K. The mark affects only D, not the state count.

When D=p^m and K=p^(m−1), the admissible r are 1,...,K, and v_p(binomial(K,r))=m−1−v_p(r). Thus the minimum is m, attained at r=1. Smaller K fails even mod p because (T^p)^K survives. For a width-1024 unmarked binary read the exact orders at e=10,11,12,20,30 are 512,513,514,518,524 respectively. A mark of depth 512 moves the nine-digit optimum down to 256.

## Replay

There are 1,860 checks against actual truncated polynomial powers, also comparing the digit calculation to direct binomial minimization.

```js
function v(x,p){if(x===0n)return Infinity;const P=BigInt(p);let k=0;while(x%P===0n){x/=P;k++;}return k;}
function valuationFormula(p,D,K){
 const jmax=Math.min(K,Math.floor((D-1-K)/(p-1)));let ans=Infinity,b=1n;
 for(let j=0;j<=jmax;j++){ans=Math.min(ans,K-j+v(b,p));b=b*BigInt(K-j)/BigInt(j+1);}
 return ans;
}
function fast(p,D,K){
 const J=Math.min(K,Math.floor((D-1-K)/(p-1)));
 if(J<0)return Infinity;
 let k=K,r=K-J,w=1,A=[0,Infinity,Infinity,Infinity];
 while(k||r){
  const B=Array(4).fill(Infinity),kd=k%p,rd=r%p;
  for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let x=0;x<p;x++){
   const nb=+(kd-b<x),nc=+(x-c<rd),j=2*nb+nc;
   B[j]=Math.min(B[j],A[2*b+c]+x*w+nb);
  }
  A=B;k=Math.floor(k/p);r=Math.floor(r/p);w*=p;
 }
 return A[0];
}
function multiply(a,b,D){
 const c=Array(D).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<D;j++)c[i+j]+=a[i]*b[j];
 return c;
}
let checks=0;
for(const p of [2,3,5,7])for(let D=1;D<=30;D++){
 let u=[0n],b=1n;for(let j=1;j<=p;j++){b=b*BigInt(p+1-j)/BigInt(j);u.push(b);}
 let f=[1n];
 for(let K=1;K<=D;K++){
  f=multiply(f,u,D);if(Math.min(...f.map(x=>v(x,p)))!==valuationFormula(p,D,K))throw Error([p,D,K]);
  if(fast(p,D,K)!==valuationFormula(p,D,K))throw Error('digit DP');
  checks++;
 }
}
function budget(p,D,e){let lo=0,hi=D;while(hi-lo>1){const k=Math.floor((lo+hi)/2);if(valuationFormula(p,D,k)>=e)hi=k;else lo=k;}return hi;}
console.log(checks, [1,10,11,12,20,30].map(e=>[e,budget(2,1024,e)]));
```
