# Primorial-grid Ramanujan variance is carried by rare arithmetic jumps

This extends [Ramanujan's growing-grid variance result](https://github.com/eliottcassidy2000/math/commit/d27fd84d096cdc63a4e739b0c4c2b51a636a55e9), which extends the archive's [fixed-grid second moment](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-877-ramanujan-truncation-second-moment.md). A variance of order 1/log L might suggest fluctuations of order 1/sqrt(log L). In this model those normalized fluctuations instead converge to zero in probability, and their variance stays bounded away from zero. A locally finite atomic rare-jump measure accounts for the discrepancy.

Let T_L(h) be the sum of c_l(h)/l over l<=L. Let Q be the primorial through y with sqrt(L)<=y<=L, condition on h=a mod Q with gcd(a,Q)=1, and take the complete-period distribution. Set X=T_L-E T_L and m(u)=sum_(d<=u) mu(d)/d. If L/y -> B in [1,infinity], then for any continuous f of compact support away from 0,

    log L E f(X) -> integral_(1 to B) f(m(u)) du/u.

For B=infinity the limiting measure on the punctured line is the sum of point masses at the nonzero m(j) with weights log(1+1/j), added together at any coincident locations; for finite B use the truncated intervals. For fixed y=L^alpha with 1/2<=alpha<1, in particular, there is a positive rare-jump weight of at least log 2 at unit amplitude (the whole interval 1<=u<2). Furthermore sqrt(log L) X -> 0 in probability, whereas its variance tends to the positive constant C from Ramanujan. These are not uniform statements on short intervals of h.

## Exact independent-prime representation

The divisor identity c_l(h)=sum_(d|gcd(l,h)) d mu(l/d) gives T_L(h)=sum_(d|h,d<=L) m(L/d). Since h has no prime factor <=y, such d can only be 1 or one prime p>y. CRT gives independent Bernoulli variables I_p=1_(p|h) of mean 1/p, unaffected by the choice of unit a. Thus

    X = sum_(y<p<=L) m(L/p) (I_p-1/p).

## Proof of the jump measure

Split at p=L/A with fixed A>1, into X_big from p>=L/A and the independent remainder X_tail. In the first block the expected number of hits is O_A(1/log L), by the prime number theorem; two or more hits cost O_A(1/log^2 L). The deterministic centering in this block tends to zero at rate O_A(1/log L). For a smooth test f supported away from zero, the no-hit term is therefore zero for large L. A single hit at p contributes f(m(L/p)) up to O_A(1/log L) in its value. Independence bounds the error of replacing its single-hit probability by 1/p by O_A(1/log^2 L) after summation. As in Ramanujan, the proportional-interval prime measure therefore yields the integral through min(A,B).

For the tail, the harmonic Möbius bound [of Ramaré and Zuniga-Alterman](https://arxiv.org/abs/2408.05969) gives |m(u)|=O(1/log(2u)). The dyadic prime bins of Ramanujan give log L Var(X_tail)=O(1/log(2A)), uniformly in the allowed y. Independence and mean zero kill the linear term in Taylor's theorem for f(X_big+X_tail), leaving at most (sup |f''|) Var(X_tail)/2. Hence A->infinity removes the remainder, and the same tail estimate makes the limiting measure finite on any compact set away from 0. Approximation by smooth tests extends to continuous compact tests there: Chebyshev and the variance bound give a uniform bound for log L times the mass a fixed positive distance from zero.

For convergence to zero at the apparent variance scale, fix A. With probability 1-O_A(1/log L) the first block is just its deterministic shift, which vanishes even after multiplying by sqrt(log L). The scaled remainder has second moment O(1/log(2A)); let A tend to infinity after L. This proves the degeneracy in probability. The variance constant is exactly the second-moment integral of the rare-jump measure; it is not the variance of a nondegenerate Gaussian limit.

## Exact finite representation replay

The check compares the original Ramanujan sum with the uncentered independent-prime representation, using common-denominator integer arithmetic. It covers 21,567 sample residues over the full surviving CRT periods.

```js
function check(L,y){
 const P=Array.from({length:L-1},(_,i)=>i+2).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;});
 const Q=P.filter(p=>p<=y).reduce((x,p)=>x*p,1),R=P.filter(p=>p>y),period=R.reduce((x,p)=>x*p,1);
 function mu(d){let z=1;for(const p of P){if(d%p)continue;d/=p;if(d%p===0)return 0;z=-z;}return z;}
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let M=1;for(let i=1;i<=L;i++)M=M*i/gcd(M,i);
 let k=0;
 for(let a=1;a<=Q;a++)if(P.every(p=>p>y||a%p)){
  for(let x=0;x<period;x++){
   const h=Q*x+a;let T=0,U=0;
   for(let l=1;l<=L;l++)for(let d=1;d<=l;d++)if(!(l%d)&&!(h%d))T+=d*mu(l/d)*(M/l);
   for(let d=1;d<=L;d++)U+=mu(d)*(M/d);
   for(const p of R)if(!(h%p))for(let d=1;d*p<=L;d++)U+=mu(d)*(M/d);
   if(U!==T)throw Error({L,y,a,x});k++;
  }
 }
 return k;
}
let checked=0;for(let L=4;L<=13;L++)for(let y=Math.ceil(Math.sqrt(L));y<=Math.min(5,L);y++)checked+=check(L,y);
console.log(checked);
```
