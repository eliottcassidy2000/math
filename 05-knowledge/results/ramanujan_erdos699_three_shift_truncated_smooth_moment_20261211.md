# Three shifted smooth divisors give a 2/3 exceptional-row exponent

**PROVED.** Let y→∞, log y=o(log X), and u=log X/log y.
For each fixed ε>0, the fraction of rows n∈[X,2X) for which
some 1≤i≤y and i<j≤n/2 lack a common prime strictly larger
than i is

    O_ε(exp(−(2/3−ε) min(log X, u log u))).

If log y≥(1+η)log u with fixed η>0, this is
exp(−(2/3−o(1))u log u). For y=(log X)^A with fixed A>0
the exceptional rows number at most
X^(1−(2/3)min(1,1/A)+o(1)). This is a simultaneous all-column
statement about actual binomial coefficients, not just about
a rational address or an unrestricted smooth-number population.
The remaining individual exceptional rows are not settled.

## Force the product of three smooth parts

Write m_a for the y-smooth part of n−a, a=0,1,2.
If some pair with i≥3 lacks a strict common prime, write
n−a=u_a v_a with u_a the i-smooth part and j/n=b/c in
lowest terms. The [whole-power cubic implication](ramanujan_erdos699_small_smooth_denominator_modular_root_sieve_20261211.md)
gives c|u_0 and v_1v_2|b(c−b)(c−2b).
If c=2, then v_1=1, so m_1≥n−1. Otherwise the cubic is
nonzero and bounded by c³, so

    (n−1)(n−2) ≤ u_0³ u_1 u_2 ≤ (m_0 m_1 m_2)³.

Thus every failure at any index 3≤i≤y forces m_0m_1m_2
to exceed Z=X^(2/3)/2 for large X. The same test works for
all these indices at once; no union over i is needed.
The fixed i=2 result above separately bounds failures by
O(X^(1/3)), which is absorbed. For i=1, if none of the
primes dividing n divides binom(n,j), the a=0 whole-power
identity implies n|j, impossible.

## Stop the product, then take its divisor moment

Combine the cubic with [Lagrange’s two-shift truncation
idea](https://github.com/eliottcassidy2000/math/commit/4e7d1132c212b57bb088f603de994caa9cb08085).
If m_0m_1m_2≥Z, select factors one at a time, counted with
multiplicity, until the product first crosses Z. This
produces e_a|m_a with Z≤e_0e_1e_2<yZ<X for large X.
The cutoff on the *joint* product is essential: it guarantees
that every divisor tuple used below has modulus ≤X.

For 0<β<1 let g_β be multiplicative with g_β(1)=1 and
g_β(p^k)=p^(kβ)−p^((k−1)β). Since all factors are
nonnegative and e^β=∑_(d|e)g_β(d), every exceptional row
contributes at least Z^β to

    sum_{d_a | m_a, d_0d_1d_2≤X} ∏_a g_β(d_a).

For any compatible triple, d_1 is coprime to its two neighbors
and gcd(d_0,d_2)≤2. The congruences for n therefore describe
one residue class modulo at least d_0d_1d_2/2, and at most
4X/(d_0d_1d_2) rows. Incompatible triples contribute zero.
Sum first over rows, then extend the now-positive upper bound
over all triples of smooth divisors. The exceptional proportion
is at most 4 Z^(−β) H_y(β)^3, with the normalized Euler factor

    H_y(β)=prod_(p≤y) [1+(p^β−1)/(p(1−p^(β−1)))].

For β bounded away from one and t=β log y, its logarithm is
O(β e^t ∑_(p≤y) log p/p)=O(t e^t), by the elementary
Chebyshev sum. In particular there is no separate unnormalized
product cost of order log log y. Choose β as the minimum
of 1−δ and (log u−2log log u)/log y, with δ>0 fixed.
Then log H_y(β)=O_δ(u/log u), negligible relative to
min(log X,u log u), whereas β log Z approaches 2/3 of the
latter scale within O(δ). Choose δ in terms of ε. When
log y≥(1+η)log u, choose δ sufficiently small that the first
bound does not bind; the 2/3−o(1) follows directly.
This improves the two-shift coefficient 1/2 because the
cubic forces product threshold X^(2/3), not sqrt(X).

## Archive, primary source, and check

[S156’s bounded feedback-state transfer](../../00-navigation/S156.md)
suggests enforcing the finite state budget before counting
completions. Here the finite budget is d_0d_1d_2≤X, not an
independence assumption on three neighboring integers.
[Lichtman–Pomerance §1, (1.2)](https://math.dartmouth.edu/~carlp/smoothfinal.pdf#page=2)
uses the standard Rankin tilt on one smooth integer. The
application here needs a positive divisor expansion inside a
truncated CRT certificate, not smooth-number asymptotics or
independence for adjacent smooth parts. The 2/3 coefficient
is a sufficient bound from this certificate, not optimality.
A fourth offset alone introduces additional irreducible
linear forms into the numerator constraint and cannot simply
increase the threshold by treating the cubic as unchanged.

Replay: 5,082 stopped witnesses, 57,232 compatible/incompatible
CRT checks, and exact weight tests at β=1 via totient sums.
The replay of the inherited cubic is in the companion proof.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pp=[2,3,5,7,11];
const factors=(n,y)=>{const f=[];for(const p of pp)if(p<=y)while(n%p===0){f.push(p);n/=p}return f;};
const prod=f=>f.reduce((a,b)=>a*b,1);
const phi=n=>{let a=n;for(const p of pp)if(n%p===0)a-=a/p;return a;};
let stopped=0,crt=0,weights=0;
for(const X of [256,512,1024])for(const y of [3,5,7,11]){
 const T=Math.ceil(X**(2/3)/2);
 for(let n=X;n<2*X;n++){
  const f=[0,1,2].map(a=>factors(n-a,y));
  if(f.reduce((d,g)=>d*prod(g),1)<T)continue;
  let D=1,z=[1,1,1];
  loop:for(let a=0;a<3;a++)for(const p of f[a]){D*=p;z[a]*=p;if(D>=T)break loop;}
  if(D<T||D>=T*y||D>X)throw Error("stopping");
  const h=z.map(e=>{let sum=0;for(let d=1;d<=e;d++)if(e%d===0)sum+=phi(d);return sum});
  if(prod(h)!==D)throw Error("divisor tilt at beta 1");
  stopped++;weights+=D;
 }
 const s=Array.from({length:X},(_,d)=>d+1).filter(d=>prod(factors(d,y))===d);
 for(const a of s)for(const b of s)for(const c of s){
  const D=a*b*c;if(D>X)break;
  let l=a*b/gcd(a,b);l=l*c/gcd(l,c);
  let count=0;for(let n=X;n<2*X;n++)if(n%a===0&&(n-1)%b===0&&(n-2)%c===0)count++;
  if(count&&l<D/2||count*D>4*X)throw Error("CRT charge");crt++;
 }
}
console.log({stopped,crt,weights});
```
