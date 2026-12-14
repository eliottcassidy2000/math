# Cubic offsets: exact prime-wheel test and a third-row barrier

The [quadratic offset construction](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) gives second-row zero runs that no local wheel can rule out. Cubics give a complete further test: some support third-row zero runs of arbitrarily long locally admissible lengths, but a translated pure cube cannot. The deciding invariant above the small primes is b²−3ac for the cubic a*j³+b*j²+c*j+d.

## Full classification

Take F(j)=a*j³+b*j²+c*j+d with integer coefficients and a≠0. An offset packet consists of F(j)-F(j0) for all j in a finite consecutive interval that starts at j0. It is locally admissible if the offsets miss some residue mod every prime. All finite packets are locally admissible exactly when the full residue image of F misses a class at every prime: an interval of p successive j visits all residues mod p.

* At p=2, F is onto exactly when a+b+c is odd.
* At p=3, F is onto exactly when b=0 and a+c≠0 mod 3, by reducing x³ to x and testing the resulting quadratic or linear function.
* For p>=5 dividing a, F is onto exactly when b=0 and c≠0 mod p (a genuine quadratic misses values, a constant also misses).
* For p>=5 not dividing a, F is onto exactly when p divides b²−3ac and p=2 mod 3.

In particular if b²−3ac is nonzero, it suffices to check the primes dividing 6a(b²−3ac). If b²−3ac=0, infinitely many primes 2 mod 3 do not divide 6a, so some finite packet is obstructed. Elementary infinitude here follows by taking 3 times the product of any proposed finite list of primes 2 mod 3, minus 1: at least one prime factor is 2 mod 3 and it is not on the list. At an obstructing prime p, no increasing p-label packet of this form entirely above p can consist of primes.

### Proof at a genuine cubic prime

Translate x by -b/(3a), remove a constant and divide by a to reduce to x³+u*x, with u=(3ac-b²)/(3a²). If u=0, multiplicative cubing is bijective exactly when gcd(3,p−1)=1. If u≠0, a collision between distinct x and y comes from x²+xy+y²=-u. With z=2y+x this is z²+3x²=-4u. The conic has p−chi(-3) points, with chi the quadratic character: sum 1+chi(-4u-3x²) over x and use sum_x chi(x²-D)=-1 for D≠0, which follows by counting (x-z)(x+z)=D. At most two of these points have x=y, so a distinct collision exists. This proves the classification without a general permutation-polynomial theorem.

## Absolute-difference consequences

F(j)=j³−j passes all primes directly because j=−1,0,1 collide whenever p is odd, and every value is even. Start at j=1 for positive half-gaps: 3,9,18,30,45,... . Its consecutive half-gaps are 3j(j+1)/2, so the first difference row increases arithmetically, the second is constant 3, and the third vanishes. Every fixed length can occur on consecutive primes *conditionally on Dickson*: for each omitted offset in the span reserve a distinct auxiliary prime larger than the span and force that offset composite by CRT. None of those congruences hits a desired form, and at the other primes the locally admissible packet retains its omitted residue because the CRT step is invertible there. This is a limitation of local wheels, not a statement about the anchored Gilbreath wall or about frequency.

An unconditional prefix with four consecutive cubic gaps is 14204423, 14204429, 14204447, 14204483, 14204543. Its top half-gaps are 3,9,18,30; then 6,9,12; then 3,3; then 0. The replay checks every integer in its span by trial division. In contrast a shifted pure cube has at least one finite obstructed prefix, regardless of its initial label once that label is above the obstructing prime. Thus a zero third row does not determine local prime feasibility: the lower-order signed shape matters.

## Exact replay

```js
const prime=n=>n>=2&&(()=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true})();
const p0=14204423, L=[14204423,14204429,14204447,14204483,14204543];
if(JSON.stringify(Array.from({length:121},(_,i)=>p0+i).filter(prime))!==JSON.stringify(L))throw Error('prime fixture');
let tests=0; const mod=(x,p)=>(x%p+p)%p;
for(let p=2;p<=23;p++)if(prime(p))for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
 const hits=new Set(Array.from({length:p},(_,x)=>mod(((a*x+b)*x+c)*x,p)));
 const test=p===2?mod(a+b+c,p)!==0:p===3?b===0&&mod(a+c,p)!==0:
   a===0?b===0&&c!==0:mod(b*b-3*a*c,p)===0&&p%3===2;
 if((hits.size===p)!==test)throw Error(JSON.stringify({p,a,b,c}));
 tests++;
}
console.log(tests,L);

```
