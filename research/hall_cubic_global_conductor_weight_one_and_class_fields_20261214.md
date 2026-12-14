# Exact cyclic conductors and weight-one levels from the Hall cubic

Let k∈Q be nonzero and let f_k(X)=X³−X²+3k²X−k² be irreducible. Let K be its cubic field, L its splitting field, and E its quadratic resolvent. Put d(k)=−27k⁴+9k²−1 and write D_E for the fundamental discriminant of E. Since d(k)=−27(k²−1/6)²−1/4<0, E=Q(√d(k)) is imaginary and Gal(L/Q)=S₃. The relative cyclic cubic conductor is exactly
```
f(L/E) = 𝔭₂^[v₂(k)=0] · 𝔭₃^(2·[v₃(k)=−1]),
disc(K) = D_E · 4^[v₂(k)=0] · 9^[v₃(k)=−1].
```
A factor is present only in the indicated lane. There 𝔭₂ is the unique prime over inert 2, and 𝔭₃ the unique prime over ramified 3. In particular, even nonzero integer parameters give explicit cyclic cubic subfields of the Hilbert class fields of their resolvents. Ramanujan observed this integer consequence in parallel; the new determination here covers all rational valuation lanes, including the exponent 2 over the quadratic field at 3. This concerns the Hall cubic family, not the exact fixed-order Erdős #600 gap.

## 1. Good primes cannot contribute relative cubic ramification

If p≥5 and v_p(k)>0, the alternate g_k(R)=R³−3kR²+R−k reduces to the separable R(R²+1). If v_p(k)<0, substitute X=kT and divide f_k(kT) by k³; reduction gives the separable T(T²+3). The splitting fields are unramified in these two cases.

For v_p(k)=0, the reduction of f_k cannot have a triple root: comparison with (X−a)³ forces a=1/3 and would force k² to equal both 1/9 and 1/27. Thus the reduction is separable or has a simple root beside a double root. In the latter case Hensel splits off the simple linear factor, leaving at most a quadratic local splitting field. Any ramification is that of a transposition and disappears over E. This also yields v_p(disc K)=v_p(D_E), equal to 1 precisely when v_p(d(k)) is odd.

## 2. Bad primes: different, conductor and Euler factor

Use [Weil's complete local field table](https://github.com/eliottcassidy2000/math/blob/5af1d78850c472c898090a349e65e28f5b5c5fab/research/hall_cubic_exact_bad_prime_fields_common_pure_cubic_20261214.md). All its split or linear-plus-quadratic lanes have L/E locally split. In a quadratic lane the cubic algebra is Q_p times the quadratic field. It contributes the same local discriminant exponent as E.

In the two irreducible lanes let A=Q_p(∛2) and M=A(ζ₃). At p=2, X³−2 is Eisenstein and the cubic extension is tame. E_p=Q₂(ζ₃) is unramified quadratic, so M/E_p is a totally ramified tame cyclic cubic of conductor exponent 1. The cubic field exponent is 2. The decomposition group over Q₂ is S₃, with inertia C₃ and no wild inertia.

At p=3, writing ∛2=y−1 gives the Eisenstein polynomial y³−3y²+3y−3. Its derivative is 3(y−1)², of A-valuation 3, so the absolute cubic different exponent is 3. E_p=Q₃(ζ₃) is ramified quadratic. The degrees 2 and 3 are coprime and both fields are totally ramified, so M/Q₃ is totally ramified of degree 6. The quadratic step M/A is tame with different exponent 1. By the tower formula the different of M/Q₃ has exponent 1+2·3=7. In the tower through E_p, whose different has exponent 1, the relative different of M/E_p has exponent 7−3=4. The [conductor–discriminant formula for cyclic extensions](https://webusers.imj-prg.fr/~christophe.cornut/M2/Ref/Milne_CFT.pdf) then gives exponent 2 for either nontrivial relative cubic character. Equivalently, [Hilbert's different formula](https://link.springer.com/book/10.1007/978-1-4757-5673-9) gives lower groups G₀=S₃, G₁=C₃, G₂=1 over Q₃ and upper wild break 1/2. This is a genuinely wild lane, not just the tame cubic with a different quadratic resolvent.

Here is the full bad-prime read for the standard two-dimensional Artin representation; T=p^(−s) and the last column is the **denominator** of the local L-factor.

| prime | valuation lane | v_p(D_E) | v_p(disc K) | Euler denominator |
|---|---:|---:|---:|---|
| 2 | ≤−2 | 0 | 0 | 1−T² |
| 2 | −1 | 0 | 0 | (1−T)² |
| 2 | 0 | 0 | 2 | 1 |
| 2 | ≥1 | 2 | 2 | 1−T |
| 3 | ≤−2 | 1 | 1 | 1−T |
| 3 | −1 | 1 | 3 | 1 |
| 3 | ≥0 | 0 | 0 | 1−T² |

The Euler factors use invariants under inertia: neither irreducible lane has C₃-invariants in the standard representation. The two nontrivial cubic characters of Gal(L/E) give the same induction to S₃. By the [Hecke theta construction and its level formula](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1242.pdf#page=9), either produces a weight-one dihedral newform of level |disc K| with nebentype the quadratic character of E. The central character of the cubic idele class character on rational ideles is trivial, since quadratic conjugation inverts it. Its L-series is ζ_K/ζ, and the table gives the bad Euler factors. This does not imply GRH or general number-field Ramanujan.

## 3. Infinitely many different resolvents in each conductor pattern

For nonzero integer k, f_k is monic with positive derivative on R, f_k(0)<0<f_k(1); its only real root lies in (0,1). Hence it has no rational root and is irreducible. This gives both possibilities at 2 with the 3-factor absent, by choosing parity. For the 3-factor present use k=a/3 with 3∤a and either parity; irreducibility at 3 now ensures the global hypothesis.

Within any such fixed progression for a, take b=1 or 3 and view the square-class radicand as the integer polynomial Q(a)=−27a⁴+9a²b²−b⁴. It is square-free as a polynomial modulo every p≥5 (the derivative can share a root only if a=0 or 6a²=b², neither a root of Q). A nonconstant integer polynomial has prime divisors at infinitely many primes, also when restricted to a fixed arithmetic progression: if C is its nonzero value at a base point, substitute shifts divisible by C times the product of a proposed finite prime list; the resulting value divided by C is 1 modulo that product but has arbitrarily large absolute value. At a fresh p∤6, choose a lift modulo p² with Q divisible by p exactly once, preserving the fixed parity and residue modulo 3 by CRT. Its square class, hence its quadratic resolvent, differs from all earlier choices. This proves infinitude separately for all four patterns without assuming square-free values of a quartic.

For even integer k the cubic conductor is 1. By [Hilbert class field reciprocity](https://webusers.imj-prg.fr/~christophe.cornut/M2/Ref/Milne_CFT.pdf), Cl(E) has a quotient of order 3. For k=2, D_E=disc K=−1588 and the exact class number is 6; the theta series has level 1588. Another example is k=4, D_E=−27076 and class number 48. The construction produces these particular cubic quotients, not the entire 3-class group or a density theorem for quadratic fields.

## Archive transfers

- [October escape/idoneal cutoff](https://github.com/eliottcassidy2000/math/blob/e87e2746229f7873e2ed0b7e218b73eb388a2c93/05-knowledge/results/escape_renewal_idoneal_20261017d.md) warns that a phase or class-number quotient can drop its conductor. Here the lower ramification groups distinguish two completions of one global pure-cubic recipe.
- [Split-place Hilbert-12 ranks](https://github.com/eliottcassidy2000/math/blob/e87e2746229f7873e2ed0b7e218b73eb388a2c93/05-knowledge/results/hilbert12_split_place_ramification_exact_rank_20261210.md) keep prime ideals as separately marked places; the norm factors 4 and 9 here differ because one prime is inert and the other is ramified.
- [The −23 dihedral theta packet](https://github.com/eliottcassidy2000/math/blob/e87e2746229f7873e2ed0b7e218b73eb388a2c93/05-knowledge/results/grh_s3_cubic_theta_type_i_exact_cancellation_20261210.md) is the explicit class-group-to-theta example for the same S₃ character. Here we transfer the level and local factors, not its analytic cancellation estimate. The [ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/ramified-frobenius) was the starting point.

## Exact reduced-form check

The integer-only code enumerates reduced primitive forms for the 24 resolvents of nonzero positive even k≤48. It verifies 3|h(E) in these cases; it is not a replacement for the local ramification or reciprocity argument.

```js
function squarefree(n){
 let y=n,s=1;for(let p=2;p*p<=y;p+=(p===2?1:2))if(y%p===0){let k=0;while(y%p===0){y/=p;k++;}if(k%2)s*=p;}return s*y;
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function classNumber(D){
 let h=0;
 for(let a=1;3*a*a<=-D;a++)for(let b=-a;b<=a;b++){
  const c=(b*b-D)/(4*a);
  if(!Number.isInteger(c)||c<a||gcd(gcd(a,b),c)!==1)continue;
  if(b<0&&(Math.abs(b)===a||a===c))continue;
  h++;
 }
 return h;
}
let tests=0, examples=[];
for(let k=2;k<=48;k+=2){
 const d=-squarefree(27*k**4-9*k*k+1), D=(d%4+4)%4===1?d:4*d;
 const h=classNumber(D);
 if(h%3)throw Error([k,D,h]);
 if(k<=12)examples.push([k,D,h]);
 tests++;
}
console.log({tests,examples});
```
