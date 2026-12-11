# Heavy atoms are stable in a quantitative window around the totient jump

**Proved.** Fix beta>1 and let the jumps be g_p^alpha,
g_p=log(p/(p−1)), with independent selection probabilities p^(−beta).
Write delta=1/beta, Z_beta=prod_p(1−p^(−beta)), and
Y=(Z_beta/u)^delta for mass cutoff u. If alpha=alpha(u) tends to 1
so that

    |alpha−1| Y² (log log(3Y))² -> 0,

then the actual number of atoms of mass at least u is asymptotic
to the heavy-label count, C_beta Y. Their uniformly counted
positions have the same limiting tilted prime law as at alpha=1.
This is true even if every alpha(u) is a collision exponent.
At a *fixed* exceptional alpha not approaching 1, the conclusion
does not follow. In particular it does not conflict with
[Fermat's dense exceptional exponents and strict fixed-exponent loss](https://github.com/eliottcassidy2000/math/commit/8312921f389161dee281b1569a96da6beae5c0cb).

## 1. Finite addresses can be ordered uniformly in alpha

For the finite prime sets with Q_A=prod_(p in A)(p−1)≤X,
the rational numbers E_A=prod_(p in A)p/(p−1) are distinct
and have reduced denominators at most X. Distinctness follows
by canceling common primes and testing the largest remaining
prime in the rational equality. Hence any two E_A differ by
at least X^(−2). In fact E_A≪log log(3X) uniformly: split at
y=log X, use the Mertens product for the smaller primes, and
note that there are at most log X/log(y−1) larger primes in
the set, each adding O(1/y) to log E_A. Therefore the log
addresses x_A(1) are separated by

    c/[X² log log(3X)].

For any prime in such a set p≤X+1. For |alpha−1|≤1/log X
the derivative of g_p^alpha is bounded by C log(p)/p, since
g_p^alpha/g_p is bounded there. Its sum over any one address
is O(log log(3X)): below y use sum_(p≤y) log(p)/p≪log y
by Chebyshev, and above y use the same cardinality bound,
each summand being O(log y/y). The combined displacement
of two log addresses is thus O(|alpha−1| log log(3X)).
It follows that every address up to height X keeps its strict
order for

    |alpha−1| ≤ c_0/[X² (log log(3X))²]

with a sufficiently small absolute c_0.

## 2. A light-label lemma controls all remaining mergers

Let M(v) count labels of weight at least v, before any merging,
and write N(u) for actual atoms above u. If all labels of
weight at least eta u have distinct positions, then N(u)≥M(u).
For any 0<rho<1,

    N(u) ≤ M((1−rho)u) + [sum_(w<eta u) w]/(rho u).

Indeed an actual atom in the second term has no label of mass
at least (1−rho)u, and has at most one label of weight at least
eta u. Therefore it needs at least rho u from its light labels.
Distinct actual atoms charge disjoint sets of those labels.
This argument allows arbitrarily many light labels at one
position and requires no arithmetic independence among them.

For the prime labels, weight at least eta u implies generalized
height prod_(p in A)(p^beta−1)^delta ≤ Y eta^(−delta)
and hence Q_A≤Y eta^(−delta), because each generalized factor
is at least p−1. Under the hypothesis in the theorem, take eta→0
slowly enough that the strict-order bound still holds at
X=Y eta^(−delta); for example use the maximum of Y^(−1) and
theta^(1/(4delta)), with theta=|alpha−1|Y²(log log(3Y))².
The [label asymptotic](https://github.com/eliottcassidy2000/math/commit/9cbe3207ea402f89d947e371b898272b6e1a78b0)
gives M(u)~C_beta Y and, by integration, total mass
O_beta((eta u)^(1−delta)) in the light labels. Taking
rho=eta^((1−delta)/2) makes the displayed upper bound
M(u)(1+o(1)). The resulting spatial count follows as well:
each label of weight at least u still supplies a distinct
actual atom, with only o(M(u)) extra atoms. Its location
moves by o(1) from the alpha=1 location uniformly in those
labels, by the derivative bound. Thus any bounded-Lipschitz
test sees the same limiting tilted law.

## Replay

Sort all 10,924 addresses at five bounded heights by exact
rational arithmetic, checking the denominator separation.
The small exponent perturbations are illustrated numerically;
the ordering theorem itself uses the analytic bound above.

```js
function primes(n){let A=[];for(let i=2;i<=n;i++){let ok=true;for(const p of A){if(p*p>i)break;if(i%p===0){ok=false;break}}if(ok)A.push(i)}return A}
const gcd=(a,b)=>a===0n?b:gcd(b%a,a),modcmp=(a,b)=>a.num*b.den-b.num*a.den;
let labels=0;const table=[];
for(const X of [32,128,512,2048,8192]){
 const P=primes(X+1),out=[],delta=1/(100*X*X*Math.log(Math.log(3*X))**2);
 function go(i,H,n,s,t){
  const z=gcd(H,n);
  out.push({num:n/z,den:H/z,s,t});
  for(let j=i;j<P.length&&H*BigInt(P[j]-1)<=BigInt(X);j++){
   const p=P[j],g=Math.log1p(1/(p-1));
   go(j+1,H*BigInt(p-1),n*BigInt(p),s+g**(1-delta),t+g**(1+delta));
  }
 }
 go(0,1n,1n,0,0);
 out.sort((a,b)=>modcmp(a,b)<0n?-1:modcmp(a,b)>0n?1:0);
 let min=Infinity;
 for(let i=1;i<out.length;i++){
  const a=out[i],b=out[i-1],N=modcmp(a,b);
  if(N<1n||a.den>X||b.den>X)throw Error("rational separation");
  if(a.s<=b.s||a.t<=b.t)throw Error("perturbed order");
  min=Math.min(min,Number(N)/Number(a.den*b.den));
 }
 labels+=out.length;table.push([X,out.length,min,delta]);
}
console.log({labels,table});
```
