# One trace-orthogonal norm ratio suffices over every proper odd prime power

[Shannon’s sparse-menu theorem](https://github.com/eliottcassidy2000/math/blob/0ed3202a3385025a63bf4314ee5d2e6333df2629) says that a set of opposite-parity branch ratios gives full orbit rank exactly when the coefficient supports of

    P_(q,λ)(Z) = ((Z−1)(Z−λ))^((q−1)/2)

cover degrees 0 through q−1. The ratios λ run through the nonsquares in the norm-one torus of F_(q²)^×. Any selected ratio permits both twists, and the required usable-line filter has no loss by the cited theorem. The menu uses cyclic translates as there; “one ratio” is not “one individual line reading.”

**Theorem.** For q=p^f with p odd and f≥2, one opposite-parity ratio suffices. In fact at least (q+1)/2−(p²−1)/8 ratios individually have full orbit rank. For every f the full sparse-menu problem depends only on which base-p digits each candidate misses. In particular Frobenius conjugation of a ratio gives no new recoverable degrees.

## No-carry rank and the finite root bound

Put h=(p−1)/2 and let f_j(λ) be the jth coefficient of ((Z−1)(Z−λ))^h. The digits of (q−1)/2 are all h. In characteristic p the polynomial factorizes as

    P_(q,λ)(Z) = ∏_(i=0)^(f−1) ((Z^(p^i)−1)(Z^(p^i)−λ^(p^i)))^h.

Each block has degrees 0 through p−1 in Z^(p^i), so digit representations are unique, with no carries. The degree with digits j_i has coefficient ∏_i f_(j_i)(λ)^(p^i). If a ratio misses a set S(λ) of base-p digits, its exact orbit rank is therefore 1+(p−|S(λ)|)^f. A menu covers a degree iff at least one chosen ratio misses none of its digits. Equivalently, full rank requires that for every digit subset of size at most f, some chosen ratio has zero missing-digit intersection with it. The coefficient polynomials are defined over F_p, so all Frobenius conjugates have the same missing-digit set.

By reciprocal symmetry,

    Z^(p−1) P_(p,λ)(λ/Z) = λ^h P_(p,λ)(Z),

so the coefficients of degrees j and p−1−j vanish together. Degrees 0 and p−1 are never zero when λ≠0. For 1≤j≤h the coefficient is

    f_j(λ) = (−1)^j λ^(h−j) Σ_(l=0)^j binom(h,l)binom(h,j−l) λ^(j−l).

After removing the nonzero monomial, this is a polynomial of degree j with nonzero endpoints in F_p. So at most ∑_(j=1)^h j=(p²−1)/8 nonzero λ anywhere in the algebraic closure are bad. In the allowed nonsquare half of the norm-one torus there are (q+1)/2 elements, strictly more than that bound whenever f≥2. This is an unconditional extension-field existence proof and count. Combined with the cited orbit rank certificate, the chosen usable cyclic translates can then be used for the integral q-denominator certificate as before.

## Prime-field replay, not a prime-field theorem

Over prime fields the elementary root bound is insufficient in general. The direct test below checks the 45 odd primes up to 199. Only 5 and 13 need two ratios in that finite range; the general prime-field minimum is not claimed. It tests the base-p digit polynomials directly in F_(p²), using the reciprocal symmetry. (The sum is evaluated in the reciprocal variable; the coefficient polynomial is palindromic and hence identical after reversal.)

```js
function report(p){
 const md=x=>(x%p+p)%p, h=(p-1)/2;
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=md(a*x);x=md(x*x);n>>=1;}return a;};
 let nu=2;while(pow(nu,h)!==p-1)nu++;
 const mul=([a,b],[c,d])=>[md(a*c+nu*b*d),md(a*d+b*c)];
 function fexp(x,n){let y=[1,0];while(n){if(n&1)y=mul(y,x);x=mul(x,x);n>>=1;}return y;}
 const C=[1];for(let j=1;j<=h;j++)C.push(md(C[j-1]*(h-j+1)*pow(j,p-2)));
 const allowed=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  if(md(a*a-nu*b*b)!==1)continue;
  if(fexp([a,b],(p+1)/2)[0]!==p-1)continue;
  const P=[[1,0]];for(let j=1;j<=h;j++)P.push(mul(P[j-1],[a,b]));
  const Z=[];
  for(let k=1;k<=h;k++){
   let x=0,y=0;
   for(let j=0;j<=k;j++){const c=md(C[j]*C[k-j]);x+=c*P[j][0];y+=c*P[j][1];}
   if(!md(x)&&!md(y)) Z.push(k);
  }
  allowed.push(Z);
 }
 const good=allowed.filter(z=>!z.length).length;
 const minimal=good?1:allowed.some(z=>allowed.some(w=>z.every(k=>!w.includes(k))))?2:0;
 return [p,good,minimal];
}
const rows=Array.from({length:197},(_,i)=>i+3)
 .filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d)).map(report);
if(rows.length!==45||String(rows.filter(a=>a[2]!==1).map(a=>[a[0],a[2]]))!=="5,2,13,2")
 throw Error("prime scan");
console.log(rows);
```

Archive links: the [necklace shifts](https://github.com/eliottcassidy2000/math/commit/d87e03e27d2461e1d6cb21d94c74c4f0354) keep a word distinct from its cyclic spectrum; the [mod-12 digit transducer](https://github.com/eliottcassidy2000/math/commit/a1063986df418ea7d2d0773ba0459df1b6f83c52) motivates separating carries from the local coefficient test; the [two-shift Fermat probes](https://github.com/eliottcassidy2000/math/commit/4695920c997a432a049ba927f980276b6e68e40d) distinguish adding a mark from repeating its conjugate.
