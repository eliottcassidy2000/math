# Sharp degree for every prime-power polynomial carry conductor

The least total degree of an integer-valued polynomial whose stabilized triangle-conductor is divisible by p^e is

    d_e(p) = p^(e−1) [1+e(p−1)]

for **every prime p, every e≥1 and any number of variables**. A pure global conductor p^e is attainable at this degree. This proves the higher-power formula left open in the [second-conductor result](https://github.com/eliottcassidy2000/math/blob/11c85865d9feeba7219204021e731af0fe6e4997/research/integer-valued-triangle-sharp-second-conductor-degree.md), using [Euler's exact p-typical recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74c16a00aa30cccb1077c82b6e6b062ea200acd5/sources/integer-valued-triangle-conductor-functional-exact-recurrence.md) in two dual Gauss-valuation arguments. Examples are 2,6,16,40,96 for the first five powers of 2 and 3,15,63 for the first three powers of 3.

## The one-variable reduction

On degree d polynomials, pairing the Newton coefficients with z^(n−1) makes the constant derivative the marked row log(1+z)/z and all nonconstant derivatives its positive z-shifts. In the integral Artin–Hasse coordinate z=E_p(t)−1, this row, up to an integral unit of constant 1, is

    F(X)=sum_{i≥0} p^(−i) X^n_i,   X=t^(p−1),   n_i=(p^i−1)/(p−1).

The positive-shift row lattice is unchanged by the unit, and the marked row itself changes by one of its positive-shift rows. Only the exponents divisible by p−1 need be kept: the others are disjoint shift sectors and do not contribute to the marked pairing. Thus write n=floor((d−1)/(p−1)) and A=Z_p[X]/X^(n+1). The exact problem is the order of [F] modulo W=A+XFA in the rational truncated ring. Equivalently, seek an integral functional λ with λ(X^j F) integral for every j≥1 but v_p(λ(F))≤−e. The equivalence follows by integral lattice duality (or Smith reduction); W is a full lattice containing A.

Set b=p^(e−1) and n*=n_e+(e−1)b=n_(e−1)+e b. Adjoin a uniformizer π with π^b=p, normalize v_π(π)=1 and substitute X=π Z throughout the following two arguments. For F(πZ) the coefficient valuations are n_i−i b. Successive differences are p^(i−1)−b, so the minimum is attained **exactly twice**, at i=e−1,e. Write ν=n_e−e b. After dividing by π^ν, its residue polynomial is Z^n_(e−1)(1+Z^b). All the higher terms have valuations tending to infinity, so reduction has finite support. The least and greatest exponents of the residues of a product are the sums of the respective extreme exponents, since the residue Laurent polynomial ring is an integral domain.

## Existence at n=n*: the top reduced exponent

Suppose [F] had order dividing p^(e−1) in the truncation at n*. Then there would be an integral Q with Q(0)=p^(e−1) and QF integral through X^n*. Let h be the least coefficient valuation of Q(πZ). Its constant gives h≤(e−1)b. Because Q has integral coefficients, the greatest exponent in its nonzero residue after dividing by π^h is at most h. Thus the greatest exponent k of the normalized residue of the product Q(πZ)F(πZ) satisfies

    n_e ≤ k ≤ n_e+h ≤ n*.

The least product valuation is g=h+ν≤n_(e−1), so the unscaled coefficient of X^k has valuation (g−k)/b<0. This is inside the required truncation, a contradiction. Consequently the marked row has order at least p^e there and lattice duality supplies a witnessing phase. It has exactly order p^e by the lower bound for e+1 below.

## Impossibility at n<n*: the bottom reduced exponent

Suppose instead that λ is a witness below n*. Write Λ(X)=sum_{j=0}^n λ(X^j)X^(−j), an integral Laurent polynomial. The coefficient of X^0 in ΛF is λ(F), so its scaled least product valuation g is at most −eb. All its negative coefficients in unscaled coordinates are integral: the one at X^(−j) is λ(X^j F).

Let h be the least scaled valuation of Λ(πZ). Since g=h+ν, we have h≤−n_e. Every exponent in the normalized residue of Λ(πZ) is at most h: its original λ coefficient was integral. The **least** exponent k of the product residue is therefore at most −n_e+n_(e−1)=−b, and also at least −n+n_(e−1)>−eb. This negative exponent yields an unscaled coefficient of valuation (g−k)/b<0. It contradicts integrality of all negative coefficients. This proves minimality without estimating an unspecified cancellation or assuming a dominant individual Newton coefficient survives.

Now 1+(p−1)n* = p^(e−1)[1+e(p−1)]. The witnessing Z_p functional can be replaced after transforming back by Newton coefficients in Z with sufficiently many p-adic digits (at most floor(log_p d) matter for fractional derivative coefficients). Multiply by the p-free part of lcm(1,…,d) to remove carry obstructions at every other prime, without disturbing the p-order.

## Why higher dimension does not save degree

If a tilted multivariate phase has order at least p^e, in [Euler’s local Smith criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a7414286bcd05d509530062fb73adb42bfa6ba2d/sources/integer-valued-triangle-eventual-carry-orders-smith.md) an offending named vector v has nonconstant derivative-column valuation β and constant derivative valuation ≤min(β,0)−e. Multiply by p^max(0,−β) and restrict the phase to the line x=t v. The nonconstant derivative on that line is integer-valued and its constant term has pole ≥e; degree has not increased. The restriction remains integer-valued on Z_p, even for p-adic Smith coordinates. Conversely the sharp univariate construction embeds in every higher dimension.

Thus the exact maximal p-primary stabilized order allowed by degree d is the largest p^e for which p^(e−1)[1+e(p−1)]≤d, with order 1 if there is no positive e. This is an exact least-degree theorem, not a height bound for an absolute shtuka.

## Archived proof mechanisms and replay

- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): the decisive radius is where exactly two p-typical terms tie, not where an individual coefficient is largest.
- [Shared height and marked integral rows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md): the same truncation must witness both primal existence and dual impossibility. Keeping a single marked row makes their extremes comparable.
- [Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): use the ramified scale π to separate the coefficient filtration, then descend the conclusion back to integral Newton coefficients. The ramified chart is a proof tool; no root or eigenline is silently added to the original polynomial phase.

The replay uses an independent modular Smith calculation in the original Newton chart, checking both adjacent degrees in twelve prime-power instances.

```js
function ord(p,d){
 let M=1,a=0;while(M*p<=d){M*=p;a++;}
 if(M===1)return 0;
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
const out=[];for(const [p,e] of [[2,1],[2,2],[2,3],[2,4],[2,5],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2]]){const d=p**(e-1)*(1+e*(p-1));const a=ord(p,d-1),b=ord(p,d);if(a!==e-1||b!==e)throw Error([p,e,d,a,b]);out.push([p,e,d]);}console.log(out);
```

## Simultaneous sharp degree for any prescribed conductor

For a positive integer M>1, the minimum total degree of one polynomial with **exact global conductor M** is max_{p^e exactly dividing M} p^(e−1)[1+e(p−1)]. Each prime gives its own lower bound. For the upper bound, take the pure prime-power phases just constructed, and sum them in the same variable. Each summand was cleared at every other prime, so at a designated prime the other summands have integral derivative rows and do not alter the marked carry class; away from the designated primes all derivative rows are integral. The sum has degree at most the maximum and the lower bound forces equality. At M=1 the zero phase suffices. Thus putting prime-power obstructions in one comparison does not add their degree costs.
