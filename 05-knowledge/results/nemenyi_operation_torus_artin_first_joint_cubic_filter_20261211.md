# The first joint cubic filter for the operation torus and the Artin base 10

**Proved unconditionally at the primes 2 and 3 of the order sieve.** The prime set passing both the 2-primary and 3-primary order tests for rational 10, and both corresponding tests for the half-sized operation torus, has relative prime density **25/72**. The torus filters alone have density 5/12. In the progression p≡1 mod 12, after selecting the common quadratic sign, the two cubic exclusions are genuinely independent, each rejecting one third of primes. This is a finite Artin sieve calculation, not the [pinned positive-density conjecture](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i).

## What is being filtered

Exclude primes p|30. For the diagonal a=b=2 of the [operation-triangle power chart](nemenyi_operation_triangle_quaternion_rank_one_fermat_returns_20261211.md) write z=(4+3i)/5 and ρ=z² in the cyclic norm-one torus of order `T=p−(−1|p)`. The maximal possible order of ρ is T/2. By the [quadratic and quartic read](nemenyi_operation_torus_artin_quadratic_and_quartic_obstructions_20261211.md), achieving the full 2-part of T/2 is equivalent to (10|p)=−1. This is also the exact 2-primary test for rational 10 in the group of order p−1.

At 3 the torus test is automatic if 3∤T; otherwise it is that z is not a cube in its torus (squaring does not change its class modulo cubes). The rational test is automatic if 3∤p−1; otherwise it is that 10 is not a cube in F_p^×.

## The cube of the angle becomes a cubic in its trace

The trace of z is 8/5. If w³=z or z⁻¹, then writing x=w+w⁻¹ gives

    x³−3x = w³+w⁻³ = 8/5.

Conversely a root x in F_p gives roots w of `w²−xw+1=0`; their cubes are z,z⁻¹ by the displayed identity. These w must be in the same type of torus as z. If z is split but w only lies in the nonsplit norm-one group, or conversely, the cube of w would lie in the intersection {±1}. This is impossible for p∤30 since z has nonzero imaginary coefficient and is not ±1. Thus on primes with 3|T the obstruction is a root of `5X³−15X−8`. The rational obstruction on primes with 3|p−1 is a root of `X³−10`.

The first cubic is irreducible over Q by reduction modulo 11 (no root), and its monic discriminant is `972/25=(18/5)²·3`. The second is Eisenstein at 2 and has discriminant `−27·100` of squareclass −3. Their splitting fields each have Galois group S₃ and different unique quadratic subfields Q(√3), Q(√−3). The intersection is Galois over Q; a common nontrivial quotient of both S₃ groups would force the same quadratic subfield, so the intersection is Q. In their compositum the only three quadratic fields have classes 3, −3, −1, by abelianizing S₃×S₃. Thus adjoining √10 adds an independent quadratic factor.

## Density table

By [Chebotarev and the factorization-type rule](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf), the two cubic Frobenius permutations and the quadratic sign of 10 range independently in `S₃×S₃×C₂` in the sense of conjugacy-class masses. Their signs distinguish the four classes modulo 12. In a cubic whose Frobenius is constrained to be even, one third is the identity (split polynomial) and two thirds are three-cycles (no root). A cubic of odd sign is not charged here: that corresponds to the prime-3 divisor not being present in the relevant group order.

| p mod 12 | 3 divides T? | 3 divides p−1? | Both prime-3 filters pass, conditional on the class |
|---:|---|---|---:|
| 1 | yes | yes | 4/9 |
| 5 | no | no | 1 |
| 7 | no | yes | 2/3 |
| 11 | yes | no | 2/3 |

Each row has mass 1/4. Independently the common prime-2 filter selects half of each row. Their total is `(4/9+1+2/3+2/3)/8=25/72`. Keeping only either one of the two prime-3 filters and the common prime-2 filter gives `(1+2/3)/4=5/12`. These are unconditional finite-cut results; they do not bound away from zero the measure of primes passing all higher prime exclusions. The same phase-vs-factorization strategy suggests examining first the ℓ=5 fields where the rational base and the quaternion norm already involve 5. Independence must be checked rather than assumed there.

## Replay

2,245 checks against explicit polynomial root counts at primes below 20,000. The final table counts observed pass rates, not a substitute for the field-theoretic density proof.

```js
const mod=(x,p)=>(x%p+p)%p;
function mul([a,b],[c,d],p){return [mod(a*c-b*d,p),mod(a*d+b*c,p)]}
function pow(x,m,p){let y=[1,0];for(;m;m>>=1,x=mul(x,x,p))if(m&1)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p%2===1}
const rows={1:[0,0],5:[0,0],7:[0,0],11:[0,0]};let checks=0;
for(let p=7;p<20000;p+=2)if(prime(p)){
 const N=p-(p%4===1?1:-1),inv=pow([5,0],p-2,p)[0],z=mul([4,3],[inv,0],p);
 const A=N%3===0,B=(p-1)%3===0;
 const torusPass=!A||!one(pow(z,N/3,p)), rationalPass=!B||!one(pow([10,0],(p-1)/3,p));
 if(A){
  let roots=0;for(let x=0;x<p;x++)if((5*x*x*x-15*x-8)%p===0)roots++;
  if(roots!==(torusPass?0:3))throw Error([p,roots]);checks++;
 }
 if(B){
  let roots=0;for(let x=0;x<p;x++)if((x*x*x-10)%p===0)roots++;
  if(roots!==(rationalPass?0:3))throw Error([p,roots]);checks++;
 }
 const b=rows[p%12];b[0]++;if(torusPass&&rationalPass&&!one(pow([10,0],(p-1)/2,p)))b[1]++;
}
console.log({checks,rows});
```
