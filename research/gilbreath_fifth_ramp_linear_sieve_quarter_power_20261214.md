# Dimension-one sieve gives a quarter-power fifth-ramp gain

The [polynomial fifth-tail construction](https://github.com/eliottcassidy2000/abstract-structures/blob/2fa4809f888a2bff5fafa9d37de32e87f37fdf30/cards/marked-ray-escape/gilbreath-polynomial-fifth-tail-by-collision-sieve.md) uses a fixed-dimensional sieve for some unspecified power. Its collision sieve is in fact **dimension one**: sieve only inert primes, and retain the splitting types of the two quadratics.

**Theorem.** For every fixed epsilon > 0, at least Ω_epsilon(sqrt(X)/log X) even caps B in [X,2X], for all sufficiently large X, admit an all-prime-admissible cold prefix of length at least **2B + c_epsilon B^(1/4−epsilon)** with first hot half-height 4. The first four ramps have unit floor and two equal peaks; the fifth is short. This is not a consecutive-prime occurrence claim.

## The local density really has dimension one

Use the [parabolic family](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md): b=1+t(t−1)/2, B=2b, and the old four charts have their opposite-center differences protected by 5 and the circle norms 4b²+1 and 8b²−3. For the fifth positive chart the new potentially opposite coincidence at an inert prime divides
```
D(t) = 4b²−9 = (t²−t−1)(t²−t+5).
```
The other fifth-to-opposite difference is ±5/2. At a split prime (p=1 mod 4), coinciding centers with opposite written signs represent the same square image, hence do not need sifting. Away from 2,3,5,19, the two quadratics have disjoint roots (their difference is 6). Their discriminants are 5 and −19. Thus the forbidden root count is
```
nu(p) = 1_(p=3 mod 4) · [ 2 + chi_5(p) + chi_(-19)(p) ].
```
The three quadratic characters of conductors 4,5,19 are independent. Across the 144 unit classes modulo 380 the counts 0,2,4 occur 90,36,18 times, so the mean is exactly one. Equivalently, expanding the inert indicator leaves one principal character and otherwise nonprincipal fixed characters. The [prime number theorem in fixed arithmetic progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf) and partial summation give product V(y) asymptotic to C/log y, C>0, and the dimension-one estimate
```
prod_(w≤p<z) (1−nu(p)/p)^(-1) ≤ (log z/log w)(1+O(1/log w)),
```
after omitting finitely many primes as below. This is smaller than the degree bound of four.

## Sieve depth and count

Fix a sufficiently large absolute p0, and require t≡0 modulo the product M of odd primes through p0. Restrict t to an interval at height T of length comparable to T. For squarefree d supported on inert primes above p0,
```
# {t in that progression and interval : d|D(t)}
 = (interval length)/M · nu(d)/d + O(nu(d)).
```
This follows directly by CRT and counting a residue class. Total absolute remainder through level R is O(R(log R)^3), since nu(d)≤4^omega(d)≤tau_4(d). For 0<epsilon<1/8 take R=T^(1−epsilon), and y=T^(1/2−2epsilon). Then s=log R/log y>2 is fixed, and the [lower Rosser–Iwaniec linear sieve](https://www.impan.pl/shop/publication/transaction/download/product/82961#page=6) has a positive main coefficient f(s). It gives Ω_epsilon(T/log T) parameters for which no inert prime in (p0,y] divides D(t); the remainder above is negligible. Larger epsilon follows by weakening the resulting exponent.

## Why those parameters pay for the tail

Set P=2(b²−1), and take L divisible by 105 with L∼y/64. After four ramps ending at half-gap 1, append 2,3,…,L+1 and then L+5. The new cold offsets lie in 2P+n(n+1); the final offset is 2P+(L+2)(L+3)+6. There are exactly 2B−4+L cold comparisons and the hot half-height is 4.

- At odd p≤p0, P=0, so all cold offsets lie in the two full images n(n+1), −n(n+3). At 3,5,7 the final residue is 12, and the two images plus 12 omit a residue (direct check). At p≥11 these images omit at least (p−5)/4>1 residues by the two-character expansion, so one final residue cannot fill the wheel. At p=2 all offsets are even.
- At p0<p≤y, every opposed coincidence is either compatible (split p) or excluded by the norm guards and D(t) sieve. Collapse compatible duplicates. For k≤5 distinct centers, the complete quadratic-character expansion leaves p/2^k−O(sqrt p) holes, uniformly in the centers, by the [Weil character bound](https://academic.oup.com/qjmath/article/75/4/1243/7749340). For p0 sufficiently large there are at least two holes even after all five **full** charts, so the final point is safe.
- At p>y, only the four old charts need expanding. They still have no incompatible coincidence, and have at least p/16−O(sqrt p) holes. For large T this exceeds L+1, so it pays for the L added cold offsets and the final hot offset without any assumption on the new center at those primes.

Since B=t²−t+2, such L has order B^(1/4−epsilon), and L+5≤b eventually. For every sufficiently large dyadic cap interval choose the t-interval mapping into it; it has length comparable to sqrt(X), the caps are distinct, and the same lower-sieve count applies.

## Local distribution of the good caps

The sieve does not need a full dyadic parameter interval. For fixed 0<delta<1/4 and eta>0 with 2delta+eta<1/2, **every** cap interval [X,X+X^(1/2+2delta+eta)] contains at least order X^(2delta+eta)/log X distinct even caps admitting 2B+c_delta,eta B^delta cold comparisons. Indeed the preimage under B=t²−t+2 has parameter length H asymptotic to (1/2)X^(2delta+eta); CRT remainders are uniform in its position. Use y=X^delta and R=X^(2delta+eta/2), so the linear-sieve ratio is 2+eta/(2delta)>2. The total remainder is O(X^(2delta+eta/2)(log X)^3)=o(H/log X). The same wheel argument applies with L∼y/64. This is a bound on gaps between **good caps**, not on gaps between actual prime starts. The quarter-power dyadic result above was also obtained independently by [Ramanujan](https://github.com/eliottcassidy2000/math/blob/e1e4dc1a042d3834efc3a34015e6c16c6f03760f/research/ramanujan_gilbreath_fifth_ramp_dimension_one_quarter_power.md).

### Local replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const n=[0,0,0,0,0];
for(let r=0;r<380;r++)if(gcd(r,380)===1){
 const q=(a,p)=>Array.from({length:p-1},(_,i)=>i+1).some(i=>i*i%p===(a%p+p)%p)?1:-1;
 n[r%4===3?2+q(r,5)+q(r,19):0]++;
}
if(n.join()!=="90,0,36,0,18")throw Error("sieve dimension");
for(const p of [3,5,7]){
 const m=x=>(x%p+p)%p,U=new Set([12%p]);
 for(let i=0;i<p;i++){U.add(m(i*(i+1)));U.add(m(-i*(i+3)));}
 if(U.size===p)throw Error("small wheel");
}
```
Here chi_(-19)(p) equals (p/19) away from 19, by reciprocity.
