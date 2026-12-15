# A rational Smith probe with known moments has a larger sharp rank cutoff

The [unconditioned exact rational probe](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md) first collides at rank a+b for the reduced positive probe z=a/b≠1. But for two lattices carrying the same rational multiplication mark, the valuation of its determinant already fixes the sum of Smith exponents. The basic collision does not respect that fixed sum.

**Result.** Put A=max(a,b), B=min(a,b). For equal-rank integer spectra known to agree in moments 0 through h−1 (moment 0 is rank), any alias at z=a/b has rank at least **hA+B**. For h=1,2,3,4,5 this is exact, with no bound on exponent width. In particular the common determinant raises the sharp abstract threshold from A+B to **2A+B**. If mean and second moment are fixed the threshold is 3A+B. At every rank above the cutoff, matching padding preserves the collision. These are exact numerical-spectrum statements, not an assertion that the sharp pairs under additional source restrictions arise in the Project 11 quotient.

## The proof charges sign runs and mass separately

Let P be the difference of spectra generating polynomials after a common monomial shift. Matching moments is equivalent to (x−1)^h dividing P, by the triangular change from powers to falling factorials. The rational alias and Gauss's lemma give P=(bx−a)Q with integer coefficients and (x−1)^h dividing Q. By reflecting exponents we may suppose a>b. Let q_i be the coefficients of Q, zero outside their finite support.

There are at least h+1 contiguous nonzero constant-sign runs: Descartes's rule gives at least h sign changes even if zeros are ignored. Also the positive and negative masses of Q are each at least h. Otherwise the two multisets encoded by Q have equal power sums through their common size and Newton's identities force equality. These are independent constraints.

For a run ending at j, the term indexed by j+1 earns a bonus at least 2b:
```
e_i = |a q_i − b q_(i−1)| − a|q_i| + b|q_(i−1)| ≥ 0,
e_(j+1) = 2b|q_j| ≥ 2b.
```
It is an equality at a zero or opposite-sign next coefficient. Sum, including the final zero. Then
```
||P||₁ = (a−b)||Q||₁ + Σ e_i
       ≥ 2h(a−b) + 2b(h+1) = 2(ha+b).
```
Since P(1)=0 this is twice the unmatched rank. Equality, for any h, requires exactly h of each sign mass in Q and exactly h+1 contiguous sign runs, each ending in coefficient ±1, with no internal bonus. The latter condition is the explicit inequality a|q_i|≥b|q_(i−1)| for successive coefficients in the same run. This reduces sharpness at higher h to a minimal equal-moment problem with a run constraint, not just a search for any equal-power sums.

## Sharp quotients through h=5

Use +1 on the left sets and −1 on the right sets, and zero elsewhere:
```
h     positive exponents     negative exponents
1     0                      1
2     0,3                    1,2
3     0,4,5                  1,2,6
4     0,8,9,17               2,3,14,15
5     6,7,44,45,68           0,23,24,61,62
```
The h=4 row is symmetric about 8.5; the nontrivial second moment is the equality 1²+17²=11²+13². The h=5 row is antisymmetric about 34; its two nontrivial centered identities are 10+11+34=27+28 and 10³+11³+34³=27³+28³. Every row has exactly h+1 contiguous sign runs. Multiplying by bx−a creates a probe collision with exactly hA+B terms per side. At a/b=2 the sharp ranks for h=1…5 are 3,5,7,9,11. A common translation can make every exponent and the common sum nonnegative.

## What this adds to the deobfuscation

Before choosing a rational comparison parameter, count the moments that the proof already fixes. The determinant always supplies the first for a common rational mark; a [quartic Smith clock](https://github.com/eliottcassidy2000/math/blob/11da2202bd22b61a6c93f81407dcbe594f5d1700/research/marked-smith-clock-first-fourth-order-in-reduced-orders.md) shows that several can coincide without giving the fourth. The finite-difference viewpoint is literal here: vanished moments become a root multiplicity, unlike just matching a scalar read. Two further archive moves: the [Project 11 ray census](https://github.com/eliottcassidy2000/abstract-structures/blob/25d95f8b15404027f5abe7911f61008cfc8753d1/translations/absolute-shtuka/primitive-rays-versus-marked-packet-progressions.md) removes repeat mass before counting candidates; the [angular conic](https://github.com/eliottcassidy2000/abstract-structures/blob/b9f100e592193f7ba81cbe7f178641060af9a433/translations/absolute-shtuka/angular-conic-couples-child-fibers.md) distinguishes local moment tests from a global coupling. Here the sign-run count is the additional constraint that coefficient mass alone loses. It neither reconstructs a marked order nor supplies the source's precision or rank.

```js
const rows=[
 [[0],[1]],
 [[0,3],[1,2]],
 [[0,4,5],[1,2,6]],
 [[0,8,9,17],[2,3,14,15]],
 [[6,7,44,45,68],[0,23,24,61,62]],
];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let h=1;h<=rows.length;h++){
 const [A,B]=rows[h-1].map(x=>x.map(BigInt));
 for(let j=0n;j<BigInt(h);j++){
  const power=L=>L.reduce((u,v)=>u+v**j,0n);
  if(power(A)!==power(B))throw Error("quotient moments");
 }
 const sign=new Map([...A.map(i=>[i,1n]),...B.map(i=>[i,-1n])]);
 const E=1n+[...sign.keys()].reduce((u,v)=>u>v?u:v);
 const at=i=>sign.get(i)||0n;
 let runs=0;
 for(let i=0n;i<E;i++)if(at(i)&&at(i)!==at(i+1n))runs++;
 if(runs!==h+1)throw Error("sign runs");
 for(let a=2n;a<=40n;a++)for(let b=1n;b<a;b++)if(gcd(a,b)===1n){
  let pos=0n,neg=0n,evalH=0n;
  for(let i=0n;i<=E;i++){
   const p=b*at(i-1n)-a*at(i);
   if(p>0n)pos+=p;else neg-=p;
   evalH+=p*a**i*b**(E-i);
  }
  const target=BigInt(h)*a+b;
  if(pos!==target||neg!==target||evalH)throw Error("collision");
 }
}
```
