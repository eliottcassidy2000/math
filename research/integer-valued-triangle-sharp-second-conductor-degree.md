# The sharp first degree for a carry of order p²

The first possible total degree of an integer-valued polynomial whose stabilized triangle-conductor is divisible by p² is

    d₂(p) = p(2p−1)

for **every prime p and any number of variables**. This supplies matching upper bounds at all primes for [Euler’s one-variable degree lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/409361b4b8bdb60a33869d2e64255a762cd33033/sources/integer-valued-triangle-prime-power-conductor-degree-lower.md), and extends the converse to tilted multivariate charts. It refines the [global conductor theorem](https://github.com/eliottcassidy2000/math/blob/6cf202129b67f26be12542974c8810c35c3e50ad/research/integer-valued-triangle-global-carry-conductor.md): two input digits in some phase do not imply a surviving order-p² carry.

## Reduce to an integral functional and change coordinates

For one variable write h(x)=sum_{n=1}^d c_n binom(x,n), with c_n∈Z_p (the constant is irrelevant). Use the integral functional L₀(z^(n−1))=c_n on Z_p[z]/z^d. If

    L(z)=log(1+z)/z,

then the coefficient of binom(x,k) in h′ is L₀(z^k L(z)). Thus an h with integral nonconstant derivative coefficients corresponds exactly to an integral functional that is integral on zL(z)Z_p[z]/z^d. Its constant derivative is the value at L(z). This is the integral row-class problem, not just a comparison of the denominators in that row.

Use the power series coordinate z=E_p(t)−1, with

    E_p(t)=exp(sum_{j≥0} t^(p^j)/p^j).

It is integral with unit linear coefficient: taking logarithms gives the product over n≥1, p∤n of (1−t^n)^(−μ(n)/n); its coefficients are integral since each exponent lies in Z_p, and the product is coefficientwise finite. In detail the logarithmic coefficient at m of the product is sum_{n|m,p∤n} μ(n)/m, equal to 1/m for powers of p and zero otherwise. The coordinate change and its inverse preserve the integral truncated ring and its positive-degree ideal.

Set X=t^(p−1). In that integral chart L becomes U(t)F(X), with U=t/(E_p(t)−1) an integral unit of constant 1, and

    F(X)=1 + X/p + X^(p+1)/p² + X^(p²+p+1)/p³ + … .

The integral span of positive multiples of L becomes exactly that of positive multiples of F, and their constant marked rows differ by a positive multiple of F. So integrality of the nonconstant coefficients and the fractional part of the marked constant can be tested in the F chart.

## Sharp lower and upper bounds

Through degree d₂−1 in t the displayed first three terms of F are the whole series. The identity

    (p−X^p)F = p+X−X^p − X^(2p+1)/p²

in this truncation has its lone nonintegral term at t-degree (2p+1)(p−1)=d₂−1. Therefore for d<d₂ it gives an integral relation with constant multiplier p. Every admissible functional must have integral pL₀(F). No such phase can have constant derivative pole order two. This proves the needed lower bound using one integral relationship among the rows.

At d=d₂, in the t-coordinate take the functional supported on just two powers, with value 1 at X^(p+1) and −p at X^(2p+1); all other basis monomials have value zero. It evaluates F to 1/p². Every positive t-power times F is read integrally: only shifts divisible by p−1 can meet either support. In X-coordinates, the only potentially nonintegral joint read is X^pF, where 1/p and (−p)/p² cancel, and the later single contribution (−p)/p is integral. All other surviving reads involve a constant coefficient. Pull the functional back through the integral coordinate substitution. The resulting Newton coefficients in Z_p can be replaced by ordinary integer representatives modulo p²; the rows of L in this degree range have denominators dividing p² over Z_p, so no fractional report changes. We obtain an integer-valued h with integral nonconstant derivative and constant pole exactly p². As in the global conductor construction, multiplying by the prime-to-p part of lcm(1,…,d₂) kills obstructions at other primes without changing the p-order. Thus a pure global conductor p² is attainable.

## Why tilted higher-dimensional directions cannot beat the bound

Suppose a multivariate phase has order at least p². In Euler’s [local Smith criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a7414286bcd05d509530062fb73adb42bfa6ba2d/sources/integer-valued-triangle-eventual-carry-orders-smith.md), some named Smith vector v has nonconstant derivative-column valuation β and its constant value has valuation at most min(β,0)−2. Multiply P by p^max(0,−β), an integer multiplier, and restrict to the affine line x=t v through zero. Its ordinary derivative is now integral-valued in the nonconstant part (by restriction of the corresponding directional derivative), with constant pole at least two. Binomial integrality on this line is valid for v∈Z_p^r and t∈Z_p. The degree has not increased, so the one-variable lower bound applies. Conversely a one-variable witness embeds in any dimension.

Degree d=p already displays a first p-adic digit gap, while degree p(2p−1) is genuinely needed for the second *stabilized* conductor digit. [The continuation proves the exact formula p^(e−1)[1+e(p−1)] for every e](https://github.com/eliottcassidy2000/math/blob/188fa08c3a66bf14490dbf40f60b885e5b917607/research/integer-valued-triangle-sharp-all-prime-power-conductor-degrees.md), using dual Gauss valuations on the same p-typical chart.

## Archive transfers and check

- [Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): use an integral change of chart before comparing which eigenline or coefficient remains fractional. The Artin–Hasse substitution here is integral in both directions.
- [Fermat/Bott digit clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md): preserve the named residue-class spacing. Putting X=t^(p−1) separates the p-typical directions exactly; dropping it would misprice the first degree.
- [Dominant monomial squareclasses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md): keep the correction in the global identity even when only the leading nonintegral term is read. Here the correction −X^p cancels the earlier pole and forces the precise new monomial t^(d₂−1).

This modular Smith replay checks the two adjacent degrees at five primes; the proof applies to every prime.

```js
function ord(p,d){
 let M=1,a=0;while(M*p<=d){M*=p;a++;}
 const inv=x=>{for(let j=1;j<M;j++)if(x*j%M===1)return j;throw Error(x);};
 const v=x=>{if(!x)return a;let j=0;while(x%p===0){x/=p;j++;}return j;};
 const rem=x=>(x%M+M)%M;
 const ell=[0];for(let j=1;j<=d;j++){const w=v(j%M)||0;let u=j,z=0;while(u%p===0){u/=p;z++;}
 ell.push(rem(((j&1)?1:-1)*p**(a-z)*inv(u%M)));}
 const R=ell.slice(1),A=Array.from({length:d-1},(_,k)=>Array.from({length:d},(_,j)=>j>k?ell[j-k]:0));
 let cost=0,k=0;
 while(k<d-1){
  let i0=-1,j0=-1,b=a;
  outer:for(let i=k;i<d-1;i++)for(let j=k;j<d;j++){
   const w=v(A[i][j]);if(w<b){b=w;i0=i;j0=j;if(!b)break outer;}
  }
  if(i0<0)break;
  [A[k],A[i0]]=[A[i0],A[k]];
  for(let i=k;i<d-1;i++)[A[i][k],A[i][j0]]=[A[i][j0],A[i][k]];
  [R[k],R[j0]]=[R[j0],R[k]];
  const t=p**b,u=inv(A[k][k]/t);
  for(let j=k;j<d;j++) A[k][j]=rem(A[k][j]*u);
  for(let i=k+1;i<d-1;i++){const z=A[i][k]/t;if(!z)continue;
   for(let j=k+1;j<d;j++)A[i][j]=rem(A[i][j]-z*A[k][j]);
  }
  for(let j=k+1;j<d;j++) R[j]=rem(R[j]-(A[k][j]/t)*R[k]);
  cost=Math.max(cost,b-v(R[k]));k++;
 }
 for(let j=k;j<d;j++) cost=Math.max(cost,a-v(R[j]));
 return cost;
}
const out=[];for(const p of [2,3,5,7,11]){const d=p*(2*p-1);const a=ord(p,d-1),b=ord(p,d);if(a!==1||b!==2)throw Error(p);out.push([p,d,a,b]);}console.log(out);
```
