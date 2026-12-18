# A two-radix main term in the unsigned narcissistic divisor triangle

The [two-digit identity](https://github.com/eliottcassidy2000/math/blob/1a5d20be595d4e0b492dc51bfb54c18d4872343e/research/narcissistic-two-digit-gaussian-seam-and-prime-obstruction.md) is T(b)=τ(b²+1)−2. The [quadratic local overlap atlas](https://github.com/eliottcassidy2000/math/blob/d8448f8664e7e98dfec2cdd5127e37e77d3d4cfc/research/narcissistic-base-census-quadratic-overlap-and-twin-deficit.md) studies the singular series for empty charts. A different, unconditional two-base result is available for the unsigned short-product divisor count.

Fix an integer shift h≥1 and 0<α≤1. In [X,2X), count the ordered pairs of odd divisors d | b²+1, e | (b+h)²+1 with de≤X^α/2. On **each base parity separately**, the mean is
```
(α² C_h / (2π²)) (log X)² + O_h,α(log X).
C_h = C_generic × product over odd p|h²+4 of
       [1 + (p+1)(1−p^(−v_p(h²+4))) / ((p−1)(p+3))].
C_generic = product over p≡1 mod 4 of (1−4/(p+1)²).
```
Every odd prime dividing h²+4 is split. In particular offsets 1 and 4 both have multiplier **23/20** from 5, offset 2 is generic, offset 8 has **179/170** from 17, and offset 14 has **59/50** from the 5² overlap. So the residue prime alone is not the whole story: the overlap depth can change the constant.

## Root compatibility and the harmonic triangle

For odd divisors d,e let R_h(d,e) count compatible pairs of roots modulo d,e. A compatible pair gives one class modulo lcm(d,e), and one class per named base parity modulo twice that. Its interval count is X/(2·lcm(d,e))+O(1). Summing the rounding errors up to product cutoff Y gives O(Y log Y): R_h≤ρ(d)ρ(e), where ρ is the odd-modulus root count, and the [one-base estimate](https://github.com/eliottcassidy2000/math/blob/1a5d20be595d4e0b492dc51bfb54c18d4872343e/research/narcissistic-two-digit-gaussian-seam-and-prime-obstruction.md#a-proved-first-moment-despite-the-open-prime-problem) gives sum of ρ up to u = u/π+O(√u log(2u)), and the harmonic sum = (log u)/π+O(1).

At an odd split prime, exponents j,k≥1 are compatible iff min(j,k)≤w=v_p(h²+4). Indeed their common truncated root must be −h/2, and that value solves the norm equation exactly to depth w. The higher side then has one Hensel lift extending this prescribed class, so there is precisely one compatible pair. If w=0 only the one-sided or absent terms remain. Their harmonic mass is 1+4/(p−1). At each positive minimum t≤w the contribution is p^−t times [1+2/(p−1)], with one equal-exponent term and two directions of larger exponent. Their sum gives the displayed multiplier.

More formally, set A_h(n)=sum_(de=n) R_h(d,e)·gcd(d,e). At a generic split prime the Dirichlet series of A_h divided by that of ρ*ρ has local factor 1−4z²/(1+z)², z=p^−s. Hence its coefficient series is absolutely summable against n^(−σ) for fixed σ>1/2; changing the finitely many overlap primes preserves this, since each modified local quotient is a polynomial plus a series analytic in |z|<1. This gives a convolution correction with finite logarithmic moments at s=1. Partial summation of the harmonic root estimate gives
```
sum_(uv≤Y) ρ(u)ρ(v)/(uv) = (log Y)²/(2π²)+O(log(2Y)).
```
Convolving with the correction inserts C_h (the absolutely summable tail contributes below O(log Y)). Thus the normalized main term follows at Y=X^α/2, with mean rounding error O(Y log Y/X). This evaluates the full short-product triangle, not merely a rectangular subset of small divisors.

## What this buys, and what it does not

Let V_b count the odd divisors up to Y. Since Y is below the square root of the odd part of b²+1, each has a distinct complementary partner there. Thus T(b)≥w_b V_b−2, with w_b=2 for even b and 4 for odd b. The mean of the linear correction is O_h(log X), again by the root count and endpoint rounding. Hence the product T(b)T(b+h) has a lower bound with leading coefficient w_b w_(b+h) α² C_h/(2π²) on the named parity. At even h the coefficient is 2C_h/π² or 8C_h/π² at α=1; at odd h it is 4C_h/π² on either parity. This is **not** a full asymptotic for the product and does not estimate simultaneous emptiness. It is an unsigned divisor analogue of one triangular region, not the missing signed Möbius/von Mangoldt cancellation in the [actual twin-prime deficit](https://github.com/eliottcassidy2000/math/blob/6eb6ce276660c464c4a93bafd432b3c995c1a1cf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md). The complement de>X/2 is a separate problem even in this model.

At h=4, 5 is a shared local prime and 23 appears in the resulting ratio. At h=8 the overlap prime is 17. In the independent [six-chunk Gilbreath veto](https://github.com/eliottcassidy2000/math/blob/5c9bd969341de9948f568b0e2d7a39aa36efac0b/research/hardy-gilbreath-six-chunk-minimum-global-wheel-veto.md), 17 and 23 appear together in the minimum additional veto bank. Both calculations keep the offset named; the common numbers don't identify the two prime tests.

The replay independently compares direct divisor enumeration and CRT interval counts at five offsets. At X=2000 the offset-14 row includes one compatible local row with gcd 25 (on top of the gcd-5 rows), so the higher-power distinction is visible already at finite size.

```js
const X=2000,Y=1000;
const D=Array.from({length:(Y+1)>>1},(_,i)=>2*i+1), A=new Map;
for(const d of D){let r=[];for(let a=0;a<d;a++)if((a*a+1)%d===0)r.push(a);if(r.length)A.set(d,r);}
function gcd(a,b){return b?gcd(b,a%b):a}
function direct(h){
 const z=[0,0];for(let b=X;b<2*X;b++){
  const d=D.filter(i=>(b*b+1)%i===0),e=D.filter(i=>((b+h)**2+1)%i===0);
  for(const x of d)for(const y of e)if(x*y<=Y)z[b%2]++;
 }return z;
}
function crt(h){
 const z=[0,0];let overlap=0;
 for(const [d,S] of A)for(const [e,T] of A)if(d*e<=Y){
  const g=gcd(d,e),l=d*e/g;
  for(const a of S)for(const b of T){
   if((a-b+h)%g)continue;
   if(g>1)overlap++;
   let x=a;while((x+h-b)%e)x+=d;
   for(let bit=0;bit<2;bit++){
    const y=x+((x&1)!==bit?l:0);
    z[bit]+=Math.floor((2*X-1-y)/(2*l))-Math.floor((X-1-y)/(2*l));
   }
  }
 }return {z,overlap};
}
const got=[1,2,4,8,14].map(h=>{const u=crt(h);if(String(u.z)!==String(direct(h)))throw Error(h);return u;});
if(JSON.stringify(got)!==JSON.stringify([
 {z:[6068,6057],overlap:21},{z:[5624,5596],overlap:0},{z:[6064,6064],overlap:21},
 {z:[5684,5654],overlap:1},{z:[6105,6100],overlap:22}
]))throw Error("independent totals");
```
