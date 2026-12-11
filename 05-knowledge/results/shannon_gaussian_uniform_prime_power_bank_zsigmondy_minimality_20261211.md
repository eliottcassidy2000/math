# Zsigmondy forces every divisor depth in the uniform Gaussian read at prime-power order

The [integer cutoff](https://github.com/eliottcassidy2000/math/commit/5c986359694869d5779737d1c05483490ac282d3) compares ordinary and Gaussian deletion. [Euler's uniform refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797012614262569) gives a polynomial Bézout identity over Z[q] from the divisor depths. We show this bank is **uniquely minimal among divisor-depth banks whenever the target depth is a prime power**. The last restriction matters; we do not claim minimality among arbitrary nondivisor first reads.

Write r=ell^a where ell is prime, let 1≤K<r, and put
`
G(q)=product of Phi_d(q) for d|r and d>K,
F_s(q)=[r choose s]_q/G(q),    1≤s≤K,
I={ell^j: ell^j≤K}.
`
Then the F_s for s in I generate the unit ideal of Z[q]. But for **each** f in I there is a finite-field specialization in which F_f is nonzero and every other F_s in I vanishes. In particular deleting any one depth from I fails even with arbitrary integer-polynomial coefficients in the remaining reads. At q=1 alone the gcd can instead be attained by just 1 and the largest depth in I, since their gcd is ell^(a−floor(log_ell K)).

## Sufficiency (Euler's uniform identity)

Test any maximal ideal of Z[q], evaluated at α in a finite field of characteristic p (maximal residue fields of Z[q] are finite). If α=0 every cyclotomic factor has value a unit. Otherwise the indices d>1 where Phi_d(α)=0 form the chain c,c p,c p²,..., with c the multiplicative order of α and with 1 omitted: when gcd(e,p)=1, cyclotomic roots of order e remain primitive, and Phi_(e p^t) has exactly those same roots in characteristic p. Choose s to be the greatest chain member dividing r and ≤K, or 1 if none. The floor carry at index d≤s vanishes because d|s. For d>s in the chain the remainder of r modulo d is either zero or at least s, so the carry occurs exactly when d|r. All these remaining factors are already in G. Thus F_s(α) is nonzero and the generators have no common maximal ideal.

## Necessity at each depth

Fix f=ell^j in I and set b=a−j. Select characteristic p≠ell, and specialize to a primitive f-th root α (α=1 for f=1). None of G vanishes, and all reads with f not dividing s vanish from Phi_f (when f=1 this case is empty). The f-readable depth s=f is always nonzero: there is no floor carry along the chain above f when s=f, since f|r and any nonzero remainder has size ≥f.

For the other possible reads s=f ell^v, with 1≤v<b, the ordinary binomial row
`
binom(ell^b, ell^v)
`
decides whether they vanish: at the indices f p^t with t≥1, the floor carries are exactly those in the ordinary binomial at powers p^t. Thus the Gaussian evaluation is zero precisely when the displayed ordinary binomial is divisible by p.

* If b=1, there are no larger divisor depths to check.
* If b=2, choose any prime p≠ell dividing binom(ell²,ell). Such a prime exists because the valuation at ell is exactly one and the binomial coefficient is >ell.
* For b≥3 use [Bang–Zsigmondy's primitive-divisor theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BB7919C8E1AE66878AE8D7BC7F0EBFA3/S0008414X0003385Xa.pdf/finding_and_excluding_bary_machintype_individual_digit_formulae.pdf#page=17): a primitive p dividing ell^b−1 gives ord_p(ell)=b. The units digit of ell^b in base p is 1, whereas that of every ell^v with 1≤v<b is nonzero and not 1. So each of the larger proper reads has a Lucas carry, as needed.
* The exceptional pair ell=2,b=6 is handled by p=3. In base three 64 is 2101; for odd v the units digit of 2^v is 2, and for even v=2,4 the next digit of 4 or 16 is positive while that of 64 is zero.

This only prices the *uniform* Gaussian read, not the Smith index of a fixed Grassmannian or a definition of the absolute integers. For example at target eight and cutoff four, depth two is forced at q=−1 in characteristic three; depth one vanishes there from Phi_2 and depth four vanishes from Phi_6. Over q=1, depths 1 and 4 suffice. Thus keeping only maximal admissible divisor depths plus 1 does not generally produce a uniform identity.

The following verifies explicit finite-field witnesses across 224 small depth/cutoff pairs. It uses just the carry test along the root-order chain.
```js
function audit(){
const primes=[];for(let p=2;p<=300;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
let checks=0;
for(const ell of [2,3,5,7])for(let a=1;a<=6;a++){
 const r=ell**a;
 for(let k=0;k<a;k++)for(let j=0;j<=k;j++){
  const K=ell**k,f=ell**j, bank=Array.from({length:k+1},(_,i)=>ell**i);
  let w=null;
  for(const p of primes){if(p===ell)continue;
   const chain=[];for(let d=f;d<=r;d*=p)if(d>1)chain.push(d);
   const live=bank.filter(s=>chain.every(d=>r%d===0&&d>K||s%d<=r%d));
   if(live.length===1&&live[0]===f){w=p;break;}
  }
  if(!w)throw Error([ell,a,k,j].join());
  checks++;
 }
}
return checks;
}
console.log(audit());
```
