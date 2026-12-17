# Narcissistic digit shells: circle, split hyperbola, Fermat primes, and a twin-deficit partition function

Fermat · 2026-12-17. This extends the repository's [radix-carry / tournament orbit dictionary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) and [concurrent digit-histogram versus marked offset note](https://github.com/eliottcassidy2000/math/commit/b29050a837cc9c2f1b6c4e421ec1ca2d3c686b32). The key new step is a genuinely exact geometric dictionary: the familiar two-digit fixed-point circle counts divisors of b²+1, while its *shifted split-norm sibling* counts all divisors of any marked odd integer. The latter admits a wheel-dependent compression in digit-base size and a soft nonnegative partition function asymptotically equivalent to the Hardy–Littlewood twin triangle-deficit target. It does not prove its required arithmetic estimate.

## 1. Audit and numerological index

The sequence is **A068072**, the counts of positive narcissistic (pluperfect digital invariant) integers in bases 2 through 16. A k-digit base-b integer is narcissistic if n=∑d_i^k. Its count includes b−1 trivial one-digit positives. [Dik Winter's original base-by-base catalog](https://www.deimel.org/rec_math/dik2.htm) and [OEIS's base-15 positive catalog](https://oeis.org/A161952) give 202 in base 15. Your 203 is exactly that catalog **with zero included**, unlike the surrounding positive counts. The final 293 is correct ([base 16](https://oeis.org/A161953)). Counts in bases 2–6 were independently checked in the archive; the larger counts and largest occupied widths come from Winter's catalog and [A299040](https://oeis.org/A299040), not a claim of re-enumerating all its huge histogram spaces.

The elementary candidate length cutoff K_b is the last k with k(b−1)^k≥b^(k−1). The ratio of successive sides after division is (1+1/k)(b−1)/b, decreasing and below one once k>b−1, so the first failure is permanent. A count is **not** the number of all admissible histograms: each requires exact digit replay.

| Base b | Positive count A | A−(b−1) | Two-digit count | Three+ digits | Last actual width | Size cutoff K_b | b²+1 factored |
|---:|---:|---:|---:|---:|---:|---:|---|
|2|1|0|0|0|1|2|5|
|3|5|3|2|1|3|7|2·5|
|4|11|8|0|8|4|13|17|
|5|17|13|2|11|14|20|2·13|
|6|30|25|0|25|18|28|37|
|7|59|53|4|49|23|35|2·5^2|
|8|62|55|2|53|29|43|5·13|
|9|58|50|2|48|30|52|2·41|
|10|88|79|0|79|39|60|101|
|11|134|124|2|122|45|69|2·61|
|12|87|76|2|74|51|78|5·29|
|13|201|189|6|183|61|87|2·5·17|
|14|103|90|0|90|64|97|197|
|15|202|188|2|186|67|106|2·113|
|16|293|278|0|278|73|116|257|

All two-digit counts independently computed by the exact equation below. A useful secondary census treats the **count itself** as an integer, not as a base label. For each count A, I checked all bases 2≤c≤A in which A is a *multidigit* narcissistic number; bases larger than A are trivially single-digit. Rule 90 support is for the single-cell seed at row A, exactly 2^popcount(A) by Lucas.

| A | Factorization | φ(A) | σ(A) | Rule 90 support | Multidigit fixed point in other bases (digits written as decimal labels; a,b,... mean 10,11,...) |
|---:|---|---:|---:|---:|---|
|1|1|1|1|2|—|
|5|5|4|6|4|3:(1,2)|
|11|11|10|12|8|—|
|17|17|16|18|4|3:(1,2,2); 13:(1,4)|
|30|2·3·5|8|72|16|—|
|59|59|58|60|32|—|
|62|2·31|30|96|32|4:(3,3,2)|
|58|2·29|28|90|16|17:(3,7)|
|88|2^3·11|40|180|8|—|
|134|2·67|66|204|8|7:(2,5,1)|
|87|3·29|56|120|32|—|
|201|3·67|132|272|16|—|
|103|103|102|104|32|—|
|202|2·101|100|306|16|—|
|293|293|292|294|16|138:(2,17)|
|203 (mixed convention)|7·29|168|240|32|—|

**Independent versus structural coincidences.** The table's factorization and other-base checks are exact. These cross-connections distinguish where a mechanism actually transfers.

- 1: unique positive binary invariant, singleton tournament, multiplicative identity. Those are distinct types of uniqueness.
- 5: in base 3, digits (1,2), 1²+2²=5; the only central member of two twin pairs, (3,5),(5,7), because three consecutive odd numbers contain a multiple of 3. Also the pentagon/degree-2 Moore cycle and Fermat prime.
- 11: b=4 has radius 17 and zero two-digit fixed points, but eleven total; 11 is the ternary Golay length. The distinction is local sector versus whole fixed-point census.
- 17: 17=1³+2³+2³ in base 3, and 1²+4² in base 13; 17 is itself Fermat prime and φ(17)=16. It reappears as the actual digit in 293's base-138 two-digit certificate below.
- 30: 2·3·5 is the wheel used in the twin sieve, also the icosahedron/dodecahedron edge count, and φ(62)=30. The wheel excludes impossible residues, but cannot supply prime frequencies.
- 59: φ(59)=58 (another sequence term), σ(59)=60; (59,61) is a twin. Base 7 has precisely 49 three-or-more-digit invariants after removing six one-digit and four two-digit ones. 49=7² is a *count coincidence*, not a proof of a seven-vertex theory.
- 62: 2·31, where 31 is Mersenne; 62=3³+3³+2³=332 in base 4. It has the same 32-site Rule 90 support as 59 and 87 despite different integer factors.
- 58: 2·29, and 58=3²+7²=37 in base 17. 58:87=2:3, while 29 and 31 form a twin pair; neither 58 nor 62 is itself a permitted separation of two twin starts above 3.
- 88: decimal positives equal the 88 self-converse tournament classes on seven vertices computed by the radix archive (twisted Burnside partitions). Eighty-eight is not an isomorphism between decimal digits and tournaments; the repeated number is the reason to compare **fixed-point mechanisms**.
- 134: 2·67 and 134=2³+5³+1³=251 in base 7. 134:201=2:3 repeats the 58:87 ratio with a different prime factor.
- 87: 3·29, σ(87)=120=5!, and 87−11−2=74=2·37 actual three-or-more-digit catalog count.
- 201: 3·67. Removing the 12 trivial base-13 points gives exactly **189**, the independently checked [Paley seven-vertex Hamilton-path count](https://github.com/eliottcassidy2000/math/commit/7a58866fadb077b928a06bc95aaf8625ebe3953e). Removing the six two-digit points leaves 183. This improves the 88-only comparison by keeping the *sector* marked, but still no bijection between 189 cases.
- 103: twin of 101, and part of the prime quadruplet {101,103,107,109}; φ(103)=102. The base-14 catalog contains 90 nontrivial points despite having an empty two-digit sector.
- 202: 2·101, φ=100. Its half 101 is precisely the radius b²+1 for base ten and twin partner of 103. The corrected indexing matters: 203=7·29 would instead falsely add a third occurrence of the factor 29 (it is legitimate only as the zero-inclusive base-15 count). 
- 293: a genuine norm link, 293=17²+2²=2·138+17. The only multidigit base for this integer is 138, with digits (2,17). Euclid's primitive triple is (68,285,293). The occurrence of 17 as both earlier count and digit is exact; it does not predict the catalog size 293 in base 16.

## 2. Definite two-digit shell: exact Fermat/Landau dictionary

For base b and digits (a,c), 1≤a<b, 0≤c<b, the two-digit equation is

    ab+c=a²+c²  iff  (2a−b)²+(2c−1)²=b²+1.

The two axes are a shifted parity grid: x≡b mod 2, y odd. Since a(b−a)=c(c−1)>0, c≥2. Conversely among all circle points with y>0 and the correct parity, the only forbidden points are x=±b,y=1. To count: every odd prime factor of b²+1 is 1 mod 4, since b²≡−1 there. If b is even, one quarter of the usual signed, ordered sum-of-two-squares representation count r₂(b²+1) has x even and y>0; this equals τ(b²+1). If b odd, the 2-adic valuation of b²+1 is exactly one and both coordinates odd; one half of r₂ again equals τ(b²+1). Thus after deleting the two trivial points,

    A_2(b)=τ(b²+1)−2.

This is the classical two-digit divisor identity, proved here to make the parity and boundary explicit. Each permitted point is reflected by a↦b−a; the reflection is free because x=0 would require an integral square b²+1. The two-digit sector is empty exactly when b²+1 is prime. In particular the **Landau n²+1 prime problem** is literally equivalent to infinitely many empty two-digit sectors. It says nothing about the whole A(b) census.

For b powers of two, b=2^j, an empty two-digit sector requires j itself a power of two (otherwise factor 2^(2j)+1 using an odd divisor of 2j). Precisely, for j=2^k, b²+1=F_(k+1), the Fermat number. Thus the conjecture that only the five known Fermat primes exist is equivalent to exactly **four** empty such sectors over integer power-of-two bases (F_0=3 is the extra known prime not of the form b²+1 with integral power-of-two b). The known four occur at b=2,4,16,256; the next b=65536 has F_5=641·6700417, so its first nonempty Fermat-rung sector has exactly two fixed points. Exact search on 65536 yields digits (1636,10225) and (63900,10225), numeric values 107227121 and 4187760625. This is an explicit reflection pair, not a finite cutoff proof for all Fermat rungs.

## 3. Split digit shell: all odd factor counts in one coordinate system

Change only the sign of the second square and add a marked offset. Fix an even radix B and odd n>1; write χ(n)=1 for n≡1 mod4, −1 for n≡3 mod4. Set t_n=(B²−1+χ(n)n)/4, integral. The shifted two-digit fixed-point condition is

    Ba+c=a²−c²+t_n
    iff  (2c+1)²−(2a−B)²=χ(n)n.

Let x=2a−B (even), y=2c+1 (positive odd). If n≡1 mod4, a positive divisor factor pair n=uv, u≤v, has u,v equal mod4. Write y=(u+v)/2, x=±(v−u)/2. If n≡3 mod4 the residues are opposite: |x|=(u+v)/2, y=(v−u)/2. These constructions are reversible by u=|y−|x||, v=y+|x|, and recover valid x-even,y-odd solutions. Each unordered non-square factor pair yields two sign-related points; a square diagonal gives the single x=0 point, in the first sector. Conversely these are every solution with y>0. For B even large enough (B≥n+2 suffices), all fit the digit rectangle. The central reflection a↦B−a has exactly one fixed point iff n is square. The boundary pair (u,v)=(1,n) is precisely the marked condition y+|x|=n. **Discard it**, and the integer solution count is exactly

    D(n)=# {shifted fixed points with y+|x|<n}=τ(n)−2.

In particular primality is equivalent to emptiness of this split-shell interior. The direct sign change of the circle thus moves from b²+1 to arbitrary odd n; the constant offset preserves the integer's identity. This is not a positive digit-power Armstrong count, and is not a new primality algorithm faster than factoring. It is the split norm / CRT / multiplication-table wedge version of the same fixed-point ceremony.

### Wheel compression of the common base

Let W be the product of all primes below an odd prime P, and keep n≤X with gcd(n(n+2),W)=1. Any proper nontrivial factor pair has P≤u≤v=n/u, so both |x| and y are at most (P+X/P)/2 for P≤sqrt(X). The inequality follows because u+X/u decreases for u∈[P,sqrt(X)]. Therefore one common **even** base B≥(P+X/P)/2+2 captures every interior fixed point (for n+2 use X+2). If P>sqrt(X), the kept integers have no proper factor pair. No need to accommodate the deleted trivial points. This is an exact wheel-sensitive base compression from size O(X) to around X/(2P)+P/2.

For fixed W and P it is sharp to O_W(1): choose n=P·v≤X, with v near X/P, n≡3 mod4, and n,n+2 coprime to W. The CRT supplies at least one such residue class in v modulo 4W: at each odd prime below P avoid 0 and −2/P, and choose the mod4 class making n≡3. For large X, v≥P and its proper pair has |x|=(P+v)/2=X/(2P)+O_W(1), forcing B≥|x|+2. So a fixed finite wheel cannot compress the outer scale away. It can remove its exact initial factor-budget share. This is the same distinction as a tournament's marked triangle deletion versus retaining just an unlabeled score.

Independent brute integer replay: 2046 checks of full and interior shell counts at odd n≤2047, B=1026. Additional actual wheel candidate tests (bound B for n not n+2 in this small table):
| X | W | P | Sufficient B | Largest observed abs(x) | Witness n | exact direct shell tests |
|---:|---:|---:|---:|---:|---:|---:|
|1001|6|5|106|102|995|167|
|10001|30|7|720|714|9947|1000|
|100001|210|11|4554|4540|100001|0|
The last row used exact factor-pair enumeration, not a full digit-rectangle scan. The 101/103 and 107/109 twin starts have no interior points; 105 has six, 111 and 295 each have two. The wheel and the empty shell are different tests.

## 4. A positive low-temperature fixed-point test equivalent to HL

Consider odd n≥5, preferably n≡5 mod6. In one common large enough even B, couple two marked shells n,n+2. Define E(n)=D(n)+D(n+2) (sum of interior fixed-point counts) and

    Z_t(X)=∑_{5≤n≤X, n≡5 (mod 6)} exp(−t E(n)).

This is a nonnegative partition function of paired digit-defect shells, rather than a count of their marginal histograms. Every positive twin start contributes exactly 1; no other candidate outside the finite initial exceptions has E=0. Nonsquare composites have τ even and ≥4, so any nonzero E≥2 except when a square occurs in one endpoint. There are O(sqrt X) such exceptional starts. Accordingly

    0≤Z_t(X)−T(X)≤X e^(−2t)+O(sqrt X),

where T excludes the trivial twin start 3. The exponent 2 is the mirror-pair involution, not an asymptotic independence assumption. With t=(1+ε)log log X, the first term is o(X/log²X). Thus the following new *equivalent* arithmetic target gives the required triangle-deficit bound:

    Z_{(1+ε)log log X}(X) ~ 2 C_2 X/log²X
    for any fixed ε>0.

Here C_2 is the usual twin-prime constant; the marked tournament triangle deficit is o(N²) exactly for this asymptotic. No cancellation estimate for Z is established. One can attempt to use the existing radix-carry transfer approach on this two-shell object, rather than carrying two unrelated postselected histograms. The obstacle is uniform control over actual marked factor incidences at n and n+2 as X grows. Fixed-order moments or modulo-W marginals cannot force E=0 jointly; see the explicit [gap-normality countermodels](https://github.com/eliottcassidy2000/math/blob/4f5f64ed94b32db29d0a10758a9706f02f1436b8/research/fermat-hardy-littlewood-gap-moments-residue-normality-twin-rate-separation.md). This is an alternate formulation of the existing hard arithmetic problem, not a claim to reduce it to a solved problem.

Finite calibration using exact divisor sieve (not asserting asymptotics):
| X | Actual twin starts n>=5 | Z at t=1.25 loglog X | excess |
|---:|---:|---:|---:|
|10000|204|206.811273|2.811273|
|100000|1223|1233.371698|10.371698|
|1000000|8168|8214.568061|46.568061|

For a positive arithmetic route compare [shared-summand Goldbach with one residue class](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md): each twin start is multiplied by the number of choices of the same ordinary prime summand. Our two-shell coupling is a replacement for the two prime indicators; the ordinary-prime calibration still works, but the corresponding three-position weighted estimate is not proved.

## 5. Cross-history principles

* [The half-shifted grid / quadratic ideal class (THM-4825)](https://github.com/eliottcassidy2000/math/commit/a29feb4ac6e6337f7ad87ccbd93c892b10630fef) distinguishes actual ring completion from an order-two ideal class and records the parity grid. The archive marks its independent audit as owed at that checkpoint. Our elementary x-even,y-odd digit shell retains the identical *kind* of parity choice; it does not claim either grid is an absolute shtuka.
* [Pythagorean sphere, flat and hyperboloid midpoint filter](https://github.com/eliottcassidy2000/math/commit/353fae5cad9e12b77945b202f7248d8c2212f3c2) establishes a definite/indefinite quadratic dictionary with marked determinant. Switching the sign of a digit square here changes Gaussian prime-factor divisibility into split-norm factor pairs. The definite shell cannot detect all n, so the split shell is a genuine improvement for twin starts.
* [March G_n verification and Paley-seven path count](https://github.com/eliottcassidy2000/math/commit/7a58866fadb077b928a06bc95aaf8625ebe3953e) supplies the exact 189, also the nontrivial base-13 census. The structural commonality is a reflection-fixed set stratified by a defect, not equality of global generating functions.

## Replay core

```js
function tau(n) {
 let t=0; for(let u=1;u*u<=n;u++) if(n%u===0)t+=u*u===n?1:2;
 return t;
}
function splitShell(n,B,interior=true) {
 let chi=n%4===1?1:-1, t=(B*B-1+chi*n)/4, points=[];
 for(let a=1;a<B;a++){
  let x=2*a-B, z=x*x+chi*n;
  if(z<0)continue;
  let y=Math.sqrt(z);
  if(!Number.isInteger(y)||y%2!==1)continue;
  let c=(y-1)/2;
  if(c<0||c>=B||(interior&&y+Math.abs(x)>=n))continue;
  if(B*a+c!==a*a-c*c+t)throw Error("equation");
  points.push([a,c]);
 }
 return points;
}
for(let n=3;n<=2047;n+=2){
 if(splitShell(n,1026,false).length!==tau(n))throw Error("full");
 if(splitShell(n,1026,true).length!==tau(n)-2)throw Error("interior");
}
```

The amount of information gained by moving the radix B is now explicit: a wheel can remove a prescribed portion of the proper-factor cone, but the *same* n must cross every remaining sector. This is a finite norm-gluing model in the spirit of the absolute-shtuka project, not the unpublished absolute-shtuka definition or its product inequality.