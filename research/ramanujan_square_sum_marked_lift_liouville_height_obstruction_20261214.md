# Split primes force a superquadratic height floor for marked square-sum lifts

Fix positive odd squarefree \(C\), \(D=2C\), and a constant bad-prime precision \(B\) supported on \(2C\), sufficiently high for the [fully marked determinant-sign test](https://github.com/eliottcassidy2000/math/blob/1298f1db3a7921ad56229da196d4abb95c0efafd/research/square_sum_periodic_integer_palettes_local_global_center23_20261214.md#addendum-the-exact-fully-marked-sign-test-at-every-odd-squarefree-center). Take \(N=Bn\), with \((n,2C)=1\). The height of an ordered positive conflict \((x,y,z)\) is \(\max(x,y)\); \(z>0\) is also marked. The minimum worst-case guarantee for admissible full marks is at least
\[
 \gg_C n^2\prod_{p\mid n}\left(1+\frac{\chi_D(p)}p\right).
\]
The bound holds already within one fixed, realized bad-prime mark. For the product of the split primes up to \(Y\), it is \(\gg_C N^2\sqrt{\log\log N}\). Thus a uniformly quadratic height *without* arithmetic loss is impossible, even though the present [constructive upper bound](https://github.com/eliottcassidy2000/math/blob/a14829c61533d0ab328fe028e8e7b346938463c9/research/square_sum_marked_conflict_height_four_positive_conjugator_20261214.md) is only \(O_{C,\epsilon}(N^{4+\epsilon})\). No matching exponent is claimed.

## Number of admissible full marks

At an odd good prime \(p\), count solutions of \(x^2+y^2-z^2=D\) using \(U=z-x,V=z+x\), so \(UV=y^2-D\). For \(1+\chi_D(p)\) choices of \(y\), the product is zero and contributes \(2p-1\) choices. Every other \(y\) contributes \(p-1\). Thus the count modulo \(p\) is \(p^2+p\chi_D(p)\). The gradient never vanishes at a solution, so at every subsequent \(p\)-digit exactly \(p^2\) lifts are available. With the bad mark fixed, there are therefore
\[
 Q(n)=n^2\prod_{p\mid n}(1+\chi_D(p)/p)
\]
full CRT marks. Each good digit is free: the corresponding trace-zero matrix is cyclic modulo \(p\), and its centralizer norm corrects the local determinant without changing the target matrix. This is precisely the good-prime step of the [marked conjugacy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md), while the fixed, realized bad-prime mark already passes the sign test. A realized starting bad mark always exists; choose a sufficiently large odd \(y\), put \(x=(y^2-D-1)/2\), and take \(z=x+1\).

## Physical height capacity is only linear

There are at most \(K_C M\) ordered positive conflicts with \(x,y\le M\), of all marks combined. This follows from the [off-diagonal rectangle argument](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md), setting its two cutoffs equal. In brief, for \(U<x\le2U\) with large \(U\), the divisor \(d=z-y\) ranges between constant multiples of \(U^2/M\) and \(U\); \(x,d\) determine \(y,z\). The mean bound \(\sum_{d\le R}\rho_D(d)=O_C(R)\) for the number of roots of \(D\bmod d\) makes the dyadic contribution \(O_C(U(1+\log(M/U)))\). Sum the bands and include the finitely many small \(x\) (each has finitely many partners since \(D\) is nonsquare). The [radial law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md) also yields this bound, but its exact constant is unnecessary.

Every ordered positive conflict covers only one full mark. Hence, more generally, the proportion of these \(Q(n)\) marks having even one conflict by height \(M\) is at most \(\min(1,K_C M/Q(n))\); the proportion with at least \(r\) distinct conflicts is at most \(\min(1,K_C M/(rQ(n)))\). Even allowing arbitrarily overlapping endpoints cannot evade this obstruction. Taking \(M\) a sufficiently small multiple of the relevant denominator gives a positive fraction of hard marks, not just a single exceptional one.

## Why split primorials obstruct a quadratic bound

For \(n=\prod_{p\le Y,\ \chi_D(p)=1}p\) (omitting bad primes), the product \(\prod_{p\mid n}(1+1/p)\asymp_C\sqrt{\log Y}\) by [Williams's fixed-progression Mertens theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): the good split primes form half the reduced classes for the fixed nonprincipal character. The prime number theorem in those same classes gives \(\log n\sim Y/2\), and hence the advertised \(\sqrt{\log\log N}\) loss. The maximal possible extra factor in this counting method has precisely this order: ignore inert factors, split the remaining primes at \(\log(3n)\), and bound the reciprocal sum beyond the cutoff by \(\#\{p\mid n:p>\log(3n)\}/\log(3n)=O(1/\log\log(3n))\). This does not prohibit a larger height obstruction from the distribution of physical points among the marks.

**Dictionary.** An exact local-to-global lift answers reachability, whereas a bounded-height lift must pay for the number of distinct marks it promises to realize. Here the CRT expansion is an explicit Euler factor and the physical capacity grows linearly. The natural next test is whether one can remove an entire power of \(N\) from the constructive bound by varying the conjugator *within* its centralizer orbit, instead of lifting a prescribed matrix.

## Exact small-prime replay (93 charts)

```js
let checked=0;
for(const C of [1,3,5,23]) for(let p=3;p<=97;p+=2){
 if(2*C%p===0||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(d=>p%d===0))continue;
 const sq=new Map();
 for(let z=0;z<p;z++)sq.set(z*z%p,(sq.get(z*z%p)??0)+1);
 let n=0;for(let x=0;x<p;x++)for(let y=0;y<p;y++)n+=sq.get(((x*x+y*y-2*C)%p+p)%p)??0;
 const e=(sq.get(2*C%p)??0)-1;
 if(n!==p*(p+e))throw Error([C,p,n,e]);
 checked++;
}
console.log({checked});
```
