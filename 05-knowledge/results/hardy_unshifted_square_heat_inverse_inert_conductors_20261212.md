# Unshifted square heat determines sparse marks at inert conductors

In [Ramanujan's sparse square-port ensemble](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md), replace the translated one-coordinate profile by just the **raw, unshifted two-coordinate return as a function of critical time**, at one matched dyadic phase. Suppose every surviving reduced conductor has only prime divisors congruent to 3 modulo 4. Then these scalar returns recover exactly the same heat invariant as the translated profile: the growing filter G, and the surviving reduced conductor/phase weights. In particular, if nothing grows and all fixed sizes are products of 3-mod-4 primes, the scalar returns identify their sizes and multiplicities.

Here reduced conductor means d/gcd(d,G) for an original fixed size d, with G the lcm of the growing sizes. No restriction is imposed on G itself. Several fixed marks that become the same reduced phase and conductor still cannot be separated. The statement uses a function of time, not one scalar observation at a single time, and does not treat general reduced conductors with split primes.

## Extract a marked axis from radial data

At a fixed dyadic phase write the limiting normalized scalar return as
```
R(τ) = Σ_(x,y ∈ Gℤ) A(x,y) exp(−2π²τ(x²+y²)/3),
A(x,y) = product of the fixed-size character factors.
```
The amplitude A is invariant under changing either sign and interchanging x,y, and is bounded by one in absolute value. At x or y zero all its factors are strictly positive. The series in q=exp(−2π²τ/3) therefore converges absolutely for |q|<1 and the scalar function uniquely determines the coefficients of q^N, i.e. the sums of A over the corresponding shells. The least positive index with nonzero coefficient is G²: there are no points at a smaller positive radius on the surviving lattice, and the four axis points at that radius all have the same positive amplitude. This recovers G without any restriction on its prime factors.

After extracting the shell at index G²s², work with coordinates divided by G. If s is a product entirely of primes p≡3 mod4, then the only integer solutions of a²+b²=s² are (±s,0),(0,±s). Indeed each p|s divides both a and b, since otherwise −1 would be a square modulo p. Divide out p and iterate. Thus this shell is exactly four times the **marked** axis amplitude A(Gs,0). Off-axis resonances never enter these coefficients.

Let L be the lcm of the reduced conductors. The rescaled axis amplitude f(s)=A(Gs,0) is L-periodic. Every residue a mod L is attained by a positive product of primes congruent to 3 mod4: set g=gcd(a,L) and use the coprime progression
```
p ≡ a/g (mod L/g),        p ≡ 3 (mod 4).
```
The moduli are coprime; here g is a product of the required primes, and [Dirichlet's theorem on primes in arithmetic progressions](https://arxiv.org/abs/0808.1408) supplies p. The product s=gp has the desired residue. For L/g=1 the first congruence is vacuous. Thus the special shells give every value of f if a period is supplied. For uniqueness when L is not supplied, take the lcm of the periods of two proposed portfolios; it still has the required prime restriction, and equality of the scalar functions gives equality of their f on that common period. Finally the primitive-harmonic inverse of the linked marked-axis theorem interprets f and yields the exact reduced weights. A known upper bound on the period permits finite determination from finitely many shell coefficients (not finitely many noisy time samples).

For instance, with growing 3- and 5-blocks the filter G=15 can itself involve a prime 1 mod4. The two fixed configurations of five 9-blocks versus one 45-block both reduce to conductor 3 and remain aliased exactly as in the translated model; the unshifted data introduce **no additional alias** within the stated class. Outside it the axis shortcut can genuinely fail: s=5 gives the radius-25 orbit containing (±3,±4) as well as the axis, so shell coefficients mix distinct amplitudes. That is an obstruction to this proof, not a counterexample to general uniqueness.

## Exact residue and shell replay

For nine periods, including 231, this checks all 461 residues via explicit 3-mod-4 prime witnesses, and verifies that every chosen shell is pure axis in the original square lattice. The all-period step follows from the argument above, not enumeration.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=x=>{if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true;};
let checks=0,biggest=0;
for(const L of [1,3,7,9,21,49,63,77,231]){
 for(let a=0;a<L;a++){
  const d=gcd(a,L),q=L/d,u=a/d;
  let p=3;while(p%q!==u%q||!prime(p))p+=4;
  const s=d*p,b=s*s;
  if(s%L!==a)throw Error("wrong residue");
  let reps=0;
  for(let x=0;x<=s;x++){
   let y=Math.floor(Math.sqrt(b-x*x));
   if(x*x+y*y!==b)continue;
   if(x&&y)throw Error("off-axis point");
   reps+=2;
  }
  if(reps!==4)throw Error("wrong shell size");
  biggest=Math.max(biggest,s);checks++;
 }
}
console.log({checks,biggest});
```
