# Fermat polynomial factors: exact prime-power reciprocal carry and a stricter weighted multiplicity budget

2026-12-22. Extends [Weil's all-degree reciprocal budget](https://github.com/eliottcassidy2000/math/blob/cbcc2d5e3b63e9c88b1d211723ed661cf92ae9ea/research/weil-fermat-all-degree-reciprocal-factor-budget-and-primitive-rotation-gates.md). The key is to retain the first e Taylor terms of the reciprocal substitution, rather than wrongly asserting that substitution modulo q also holds modulo q^e. The five-Fermat-prime conjecture remains open.

## 1. The exact higher-order reciprocal bound

Let T=2^(n-1), n>=2, q prime dividing F_n=2^(2T)+1. By the classical strengthened Fermat factor rule q=1+uT with u a positive multiple of 8 ([Conrad, Theorem 2.2](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)). Let D(X)=sum_{j=0}^d a_j X^j be an integer polynomial of degree d>=2, A=sum |a_j|. Assume q^e divides D(T), for 1<=e<=d. Define
```
R_k(u) = sum_{j=k}^d a_j binom(j,k)(-1)^(j-k) u^(d-j)
S_e(q,u) = sum_{k=0}^{e-1} q^k R_k(u)
C_e = sum_{j=0}^d |a_j| sum_{k=0}^{min(j,e-1)} binom(j,k).
```

Then q^e divides S_e(q,u) EXACTLY, because
u^d D(T) = sum_{k=0}^d q^k R_k(u)
by T=(q-1)/u. The truncated reciprocal integer need not be zero, and it has a particularly useful nonzero certificate:
```
S_e(q,u) = (-1)^(d-e+1) a_d binom(d-1,e-1) mod u.
```
Indeed q=1 mod u, and only j=d survives modulo u. The partial binomial sum is the displayed coefficient (the elementary alternating-prefix identity). Therefore S_e cannot vanish when u>|a_d| binom(d-1,e-1).

Since q/u=T+1/u>1, each k<=e-1 term of S_e is bounded by its coefficient times q^(e-1) u^(d-e+1). Thus
q^e <= |S_e| <= C_e q^(e-1) u^(d-e+1).
Substitute u<q/T and cancel to obtain the **genuine prime-power inequality**
```
C_e q^(d-e) > T^(d-e+1).
```
For e=1 this is Weil's bound with C_1=A. For e=d it instead says C_d>T, so degree-d divisibility by a Fermat prime is impossible beyond C_d and the nonzero-remainder gate. For e>d apply the e=d obstruction. All steps are integer; the q^e congruence is for S_e, NOT R_0.

If D has no roots -1/u for positive multiples u of 8 then q divides nonzero R_0 and q<=A u^d, so u^(d-1)>T/A. Hence all e satisfy the nonzero gate once T>A U^(d-1), where U=|a_d| max_{0<=j<=d-1} binom(d-1,j). More generally remove the finitely many reciprocal linear factors of D. If D=(-) (uX+1)^r E(X) with primitive linear factor and E(-1/u) nonzero, on the exceptional fixed-u lane q=uT+1 the eventual valuation is exactly r: q cannot divide the fixed nonzero integer u^deg(E) E(-1/u) once q is larger. This treats the excluded rational-root cases separately.

## 2. The weighted multiplicity budget

Let P be any positive divisor of D(T) supported on Fermat primes, with distinct q_i and exponents e_i. For sufficiently large T (under the no-reciprocal-root assumption), each e_i<=d-1. Put N=sum e_i and E=sum e_i/(d-e_i). The new individual inequalities imply
```
P > T^(N+E) / product_i C_(e_i)^(e_i/(d-e_i)).
```
Since P<=|D(T)|<=A T^d, one has
```
T^(N+E-d) < A product_i C_(e_i)^(e_i/(d-e_i)).
```
This is effective pattern-by-pattern, not a limiting estimate. For exact integer tests raise both sides to L=lcm(1,...,d-1). In particular, for every fixed polynomial and all sufficiently large T the pattern must satisfy
```
sum_i [e_i + e_i/(d-e_i)] <= d.
```
A uniform sufficient threshold: first force N<=d-1 by Weil's preceding theorem (T>2A²), ensure the nonzero gate and T>C_d, and additionally take T>(A (2^d A)^(d-1))^L. If the weighted budget fails, N+E-d>=1/L while E<=d-1 and every C_e<=2^d A, contradicting the strict bound. This threshold is deliberately conservative; the exact integer pattern inequality is much sharper.

Consequences:
* The saturated branch N=d-1 is **necessarily squarefree**. Indeed e_i/(d-e_i)>=e_i/(d-1), with strict inequality for a repeated factor. For N=d-1 the budget is already tight when all e_i=1.
* The largest possible exponent is at most d-ceil((sqrt(4d+1)-1)/2). This follows from e+e/(d-e)<=d iff e<=(d-e)^2.
* A cubic pole has no repeated Fermat prime factors at large rungs. A quartic can allow a square of one prime, but if such a square is present it cannot share even one further Fermat prime; its saturated three-prime case is squarefree. For d=5 the largest exponent is three.
* Together with Weil's cofactor gate, if the saturated branch occurs then D(T)/a_0 is a product of exactly d-1 DISTINCT Fermat primes and v2(a_1)>=v2(a_0)+3. A repeated prime divisor in this normalized factor rules out that entire branch without factoring the large Fermat number.

Here is the full count of allowed multiplicity partitions (not claimed locally realizable), compared to Weil's unweighted partitions with 1<=N<=d-1:

| degree d | max exponent | allowed weight partitions | unweighted |
|---:|---:|---:|---:|
|2|1|1|1|
|3|1|2|3|
|4|2|4|6|
|5|3|7|11|
|6|4|12|18|
|7|4|18|29|
|8|5|29|44|
|9|6|43|66|
|10|7|65|96|
|11|8|95|138|
|12|9|135|194|

The budget concerns q-adic multiplicity in D(T); P can contain each Fermat prime even more times than its multiplicity in F_n. We do not infer that a repeated factor of D(T) is repeated in F_n.

## 3. Exact tests

The following deterministic integer controls construct D divisible by q^e at known Fermat prime factors, then check the truncated carry identity modulo q^e, the independent nonzero test modulo u, and the height inequality. The JS replay used the same seeded LCG; 1,232 cases passed the u gate, including 992 with e>=2, and 88 were deliberately skipped for lack of that gate. Constructed examples do not prove the large-rung nonexistence of any actual Fermat factor.

```js
function binom(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
function abs(x){return x<0n?-x:x}
let seed=12491;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let checked=0,skipped=0,nontriv=0;
for(let [T,q] of [[16n,641n],[32n,274177n],[32n,67280421310721n]]){
 let u=(q-1n)/T;
 for(let d=2;d<=9;d++)for(let e=1;e<=d;e++)for(let rep=0;rep<10;rep++){
  let a=Array.from({length:d+1},()=>BigInt(rand(19)-9));a[d]=BigInt(1+rand(3));
  let mod=q**BigInt(e),v=0n;for(let j=1;j<=d;j++)v+=a[j]*T**BigInt(j);
  a[0]=((-v%mod)+mod)%mod;
  let S=0n,C=0n;
  for(let k=0;k<e;k++)for(let j=k;j<=d;j++){
   let z=a[j]*binom(j,k);
   S+=q**BigInt(k)*z*((j-k)&1?-1n:1n)*u**BigInt(d-j);C+=abs(z)
  }
  let c0=a[d]*binom(d-1,e-1)*((d-e+1)&1?-1n:1n);
  if((S-c0)%u||S%mod)throw Error("congruence");
  if(u<=abs(c0)){skipped++;continue}
  if(!S||abs(S)>C*q**BigInt(e-1)*u**BigInt(d-e+1)
      ||C*q**BigInt(d-e)<=T**BigInt(d-e+1))throw Error("height");
  checked++;if(e>=2)nontriv++
 }
}
console.log({checked,skipped,nontriv});
// {checked:1232,skipped:88,nontriv:992}
```

Three fresh archive connections:
* [September reciprocal Laurent-source boundary jet](https://github.com/eliottcassidy2000/math/commit/d5545210bc3a6220563e8e0c7fac19029f3ec92e) distinguishes exact reciprocal transport from clipping at a polynomial boundary. Here the missing higher-order q-jet is the essential correction, rather than merely reusing the first reciprocal residue.
* [August finite binomial Hensel peel contact](https://github.com/eliottcassidy2000/math/commit/77ea076e6b5aae58c538ad4b05309a9d4662d91a) retains the exact terminal coefficient of a finite binomial truncation. Here that boundary coefficient modulo u cannot vanish above a fixed threshold and yields the sharper prime-power height.
* [September audited Collatz row-braid and Zsigmondy lanes](https://github.com/eliottcassidy2000/math/commit/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8) distinguishes primitive-factor order from additional modular precision. Here q having order 4T only supplies its congruence q=1+uT; the q^e condition needs its separate carry, not an unproved lifting of that order.

This strengthens an all-degree necessary polynomial-factor constraint. It does not prove that every sufficiently large Fermat number is composite or solve the exactly-five-primes conjecture.
