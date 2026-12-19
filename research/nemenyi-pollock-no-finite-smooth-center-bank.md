# No finite prime bank repairs every tetrahedral corner target

The [fixed smooth-center obstruction](https://github.com/eliottcassidy2000/math/blob/5cc94e499fa5069e110103a235a0dc125d8c7291/research/euler-pollock-fixed-smooth-center-bank-obstruction.md) excluded banks that omit 137. **The omission is unnecessary:** for every finite set S of allowed center primes, infinitely many powers of two a give an excluded target that no S-smooth center repairs in the fixed 1:3 tetrahedral chart. The targets may depend on S. This is not an assertion about unrestricted centers or the five-term Pollock conjecture.

On the [missing shell with deficit 24a−48](https://github.com/eliottcassidy2000/math/blob/06fae1c1da124037db41f4cfb27ad6a28af44825/research/pollock-near-ceiling-integral-shell-deep-split-obstructions.md), three times the tetrahedral target is
```
H(a)=4aF(a),    F(a)=28a²−18a+35.
```
If b is an admissible replacement center, necessarily b|H(a) and the forced norm is (H(a)−28b³+4b)/(3b). For a≥32 a repair must satisfy a<b<4^(1/3)a: at b≤a−1 the upper chart height is less than H(a), since 112(a−1)³−4(a−1)<H(a); at b=a the old shell is excluded; and at b≥4^(1/3)a already the lower height 28b³−4b exceeds H(a). Both height bounds use 0≤Q<28b².

## The octahedral obstruction is stronger on dyadic centers

For the same forbidden shell set H_o(a) to three quarters of its octahedral total. It equals 28a³+3aQ+2a=2a(56a²−36a+73). At every dyadic a=2^j≥32, **no replacement center at all** works in the 1:3 four-term octahedral chart; no smoothness condition is needed. The upper height at b≤a−1 is at most 112(a−1)³+2(a−1)<H_o(a), the original b=a misses positivity, and the lower height at b≥2a is at least 28(2a)³+4a>H_o(a). Any remaining candidate b is strictly between a and 2a, so v₂(b)≤j−1. Necessarily b divides H_o(a), whose exact 2-adic order is j+1. Consequently H_o(a)/b is divisible by four. The forced norm (H_o(a)/b−28b²−2)/3, if integral, is **2 mod 4**, whereas x²+3y² for x≡y (mod 2) is always 0 mod 4. This rules out all such b simultaneously. It does not rule out different chart shapes or additional octahedral summands.

## The tetrahedral seed 32

Take a=2^j with j≡5 modulo any common multiple of the orders of 2 modulo 9, 71², 9377², and the odd primes in S. Then F(a)≡F(32)=3·9377 at all those moduli. The odd prime 3 and the prime 9377, if allowed, each occur only to the first power in H(a); no other odd prime of S can occur. Thus b/a=r/s with r an odd divisor of 3·9377 and s a power of 2. Only two choices fall in (1,4^(1/3)):
```
r=3, s=2;              r=9377, s=8192.
```
The odd part 1 has no eligible ratio, and the only ratio in (1,2) with odd part 28131 is 28131/16384, above 4^(1/3).

For **3/2**, the forced norm is (35a²−144a+292)/9, with numerator 6 mod 9 on the chosen progression. It is not integral.

For **9377/8192**, write its forced norm as
```
[4s³F(a) − 28r³a² + 4rs²] / (3rs²).
```
At a=32, the denominator is 1 mod 71 and the numerator is 2130 mod 71², i.e. exactly one factor of 71. This valuation holds on the entire progression. If this forced norm is integral, it is still not represented by x²+3y²: since 71≡2 mod 3, any norm divisible by 71 must have both coordinates divisible by 71 and hence be divisible by 71². No assumption that prime 71 or 9377 is omitted from the allowed bank is used.

Thus one height-admissible divisor is eliminated by nonintegrality and the other by an inert prime. Allowing a new prime into the center bank no longer defeats the obstruction: all such primes are controlled by the same choice of seed and variable period.

```js
const F=a=>28n*a*a-18n*a+35n,p=9377n,a=32n;
for(let j=2n;j*j<=p;j++)if(p%j===0n)throw Error("not prime");
if(F(a)!==3n*p||F(a)%9n!==6n||F(a)%(p*p)===0n)throw Error("seed valuations");
if(28131n**3n<=4n*16384n**3n||9377n**3n>=4n*8192n**3n)throw Error("height ratios");
const s=8192n,r=p,n=4n*s**3n*F(a)-28n*r**3n*a*a+4n*r*s*s,D=3n*r*s*s;
if(n%5041n!==2130n||D%71n!==1n||(35n*a*a-144n*a+292n)%9n!==6n)throw Error("local receipts");
for(let z=0;z<71;z++)if(z*z%71===68)throw Error("-3 unexpectedly square");
```
