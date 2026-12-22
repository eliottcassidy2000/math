# Primitive four-site attraction with all-height polylogarithmic deficit

2026-12-22. This strengthens [Neményi's fixed-degree doubling chart](https://github.com/eliottcassidy2000/math/blob/ab3453cbdc173282ac7453ae084540ec1228de37/research/nemenyi-erdos-four-site-primitive-polynomial-doubling-law.md) from an X^(1+o(1)) exponent to a uniform quantitative lower bound. It is a limiting CRT moment result, not pointwise #367.

**Theorem.** For all sufficiently large X, with L=log X, there exist 0<a<b<c<=X with gcd(a,b,c)=1, c/X→1, and
```
A_4(a,b,c) >= X / L^(3/2+o(1)).
```
Thus primitive faces attain the leading log-height up to (3/2+o(1))log log X at every height, vastly smaller than the sqrt(log X)/log log X correction scale. Neither the positive correction nor its optimum is asserted.

## Exact mixed division chart

Begin (A,B)=(t,1), t even. First perform the doubling
```
D(A,B)=((A²+B²)²,4AB(A²-B²)).
```
Thereafter use either D or the following tripling T, in any order:
```
U=A⁴+6A²B²-3B⁴, V=3A⁴-6A²B²-B⁴,
T(A,B)=(A U², B V²).
```
Tripling preserves the four named square classes because
```
A U² ± B V² = (A ± B)(A⁴ ± 4A³B - 6A²B² ± 4AB³+B⁴)².
```
All identities are literal polynomials (the x-coordinate tripling on y²=x³-x). Doubling has the square identities A'±B'=(A²±2AB-B²)². In either case A odd, B even persists. If p is an odd prime, a common prime divisor of the tripled outputs is impossible for coprime inputs: if p divides A or B, the opposite output is a unit; if both are units, U=V=0 implies 3A²=B² by 3U-V=8B²(3A²-B²), then U=-8A⁴, contradiction. The corresponding doubling check is immediate from A²+B² and AB(A²-B²). Thus coprimality persists integrally.

Consequently A,A+B,A-B are squares and B=t(t²-1)R² throughout. The four named factors are pairwise coprime, since A is odd and B even. The sites a=B(A+B), b=2AB, c=A(A+B) have exactly gcd one and are increasing if 0<B/A<1. Their face gcds contain B,A-B,A+B,A; indeed gcd(a,b)=B, gcd(a,c)=A+B, gcd(b,c)=A; the remaining face has gcd(A-B) times at most a fixed factor by subtracting differences. No prime from distinct named square factors interferes.

## Height control uniform in the composition length

Write r=B/A and d for the product of degrees 4 and 9 used so far. In these normalized coordinates:
```
r_D = 4r(1-r²)/(1+r²)²,
r_T = r(3-6r²-r⁴)²/(1+6r²-3r⁴)².
```
For 0<=r<=1/4, each next ratio is at most m²r and at least m²r(1-Cr²), m=2 or3, with one universal C. For A the logarithm satisfies
```
log A' = m² log A + O(r²),  log A' >= m² log A.
```
Indeed the additional factor is (1+r²)² or (1+6r²-3r⁴)². Let d be the final degree. If d/t→0 then all intermediate r_i<=d_i/t<=d/t, and sum_i r_i² <= C'(d/t)², because d_i increases at least geometrically by 4. Multiplying the ratio inequalities gives
```
r_final = (d/t)(1+O(d²/t²)).
```
Iterating the log A inequality, with suffix multiplier d/d_{i+1}, gives log A = d log t+O(d²/t²): the error sum is bounded by C d/t² sum_i d_i <= C'' d²/t². Therefore
```
log c = 2d log t + O(d/t).
```
All implied constants are absolute, not dependent on the word length. This uniformity is the key additional ingredient.

## Every X, not merely a fixed-degree asymptotic

The semigroup d=4^a 9^b, a>=1,b>=0, has successive multiplicative gaps tending to 1. For any fixed epsilon>0, take a finite epsilon-net of residues b log 9 mod log 4 (irrational rotation), then for every sufficiently large log Y choose a nonnegative a>=1 such that log Y-epsilon<=a log4+b log9<=log Y. This proves the assertion without any effective equidistribution estimate.

Let Y=L/(2 log L) and choose the largest available d<=Y; then d/Y→1. Set t_0=exp(L/(2d))=L^(1+o(1)), t_0>=L. Take an even integer t (a bounded number of units below t_0) with c<=X. More explicitly choose t=2 floor(t_0/2)-2K for an absolute K larger than the error constant above. Since d/t_0=o(1), the log c estimate shows 0<=log(X/c)=O(d/t_0)=o(1); the fixed subtraction compensates the positive O(d/t_0) term. This proves c/X→1 with gcd one.

Let C be the product of the four named square-core roots. The factors are coprime, so C is integer and
```
C²=A(A+B)(A-B)B/[t(t²-1)]
  = A⁴ r(1-r²)/[t(t²-1)].
```
The uniform estimates yield C=(1+o(1))c sqrt(d)/t². In particular C = X/L^(3/2+o(1)). The factor sqrt(d), previously hidden in the leading coefficient of the denominator polynomial, is important when d varies with X.

Each prime p|C has a marked triple cluster of depth k>=2v_p(C) with common four-way depth zero and pair tail delta>=0. From [Heraclitus's exact triple moment](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md), local J_4=J_3+M_p-1 at such a prime (the fourth site's nontrivial factor lives in a disjoint residue class). J_4/M_p^4 >= p^(k/2) at all sufficiently large p, uniformly in k>=2,delta>=0: subtracting the q term in the exact formula leaves at least 3/q in the expansion of the relative factor, while M_p^4=1+O(1/p). For the finitely many smaller primes the marked depth contributes p^(k/2) times a fixed positive constant. For p not dividing C, expand the product in w_p-1>=0 to get J_4>=1+4(M_p-1); the normalized product of these baselines is bounded below by an absolute constant. Consequently A_4>=c0 C. This avoids the earlier exp(-O(omega(C))) loss, which would be too large on the correction scale.

The local correction on all but residue primes dividing t(t²-1) has even depth, consistent with [Euclid's sqrt(40) upper ceiling for even-face inventory](https://github.com/eliottcassidy2000/math/blob/d8346991f53e4e322e30335af52f1f45353937e1/research/euclid-erdos-primitive-elliptic-even-face-correction-sqrt40.md). The exceptional part has log-size O(log L); pricing it independently cannot change the main correction constant. A construction achieving positive first correction remains a separate prime-allocation problem.

## Archive transfers

* [Fruit elliptic inverse-tripling and ternary tree, Sep 21](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/prime_shells_20260921_elliptic.md) supplies the distinction between tripling as a degree-nine elliptic map and a mere threefold word lift. Here the literal division polynomial, not a tree relabeling, preserves the square classes.
* [LRC/Collatz local-global gates, Sep 30](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/procgen_localglobal_20260930_lrc_collatz_primes.md) distinguishes the <2,3> scaling orbit and the archimedean size defect. Here <4,9> is actually used to fill the archimedean height gaps after paying the local gcd constraint.
* [THM-3536 Berggren angle languages](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/01-canon/theorems/THM-3536-berggren-angle-languages-signed-c4-and-harmonic-density.md) uses a normalized projective slope and proves comparison estimates uniformly over prefixes rather than a single root. The uniform bound in d/t is the corresponding projective control here (not an identification of the maps).

## Exact integer replay

```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
function sqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function sq(n){let a=sqrt(n);return a*a===n}
let count=0;
for(let t of [2n,4n,6n,10n,22n,100n,1000n])
for(let w of ["2","22","23","232","233","223","2332","2323","2223","2333","2233"]){
 let A=t,B=1n;
 for(let e of w){
  let a=A,b=B;
  if(e==="2"){A=(a*a+b*b)**2n;B=4n*a*b*(a*a-b*b)}
  else{A=a*(a**4n+6n*a*a*b*b-3n*b**4n)**2n;B=b*(3n*a**4n-6n*a*a*b*b-b**4n)**2n}
  if(gcd(A,B)!==1n||A%2n!==1n||B%2n!==0n||!sq(A)||!sq(A+B)||!sq(A-B)||B%(t*(t*t-1n))!==0n||!sq(B/(t*(t*t-1n))))throw Error("chart");
  count++
 }
 let n=B*(A+B),m=2n*A*B,k=A*(A+B);
 if(gcd(gcd(n,m),k)!==1n||!(0n<n&&n<m&&m<k))throw Error("offset");
}
return count; // 238
```
