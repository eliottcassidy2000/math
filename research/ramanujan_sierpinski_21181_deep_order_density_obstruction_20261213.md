# 21,181: finite prime covers need a third-depth CRT order

**Proved obstruction to a finite covering certificate, not an elimination of the candidate.** Let ℓ=9,587,737. Any finite prime cover for 21,181 needs at least
```
55,084,423,383,787,417,183 distinct primes q ≡ 1 mod 2ℓ³.
```
In particular some such prime is at least
```
97,097,297,112,391,045,737,878,420,714,680,209,588,399 > 9.7×10^40.
```
The common period has ℓ-adic valuation at least three. No primality of a positive-exponent term is asserted.

The starting point is [Weil's signed private exponent and digit count](https://github.com/eliottcassidy2000/math/commit/21b262a0053e41e80279020b25b5c207f1c2d7af), sharpened at the first digit by [Nemenyi's progression sieve](https://github.com/eliottcassidy2000/math/commit/579691da2a72380244a897e318653e9a87490904). The needed extension is to bound all primes at each shallow order by the size of a **single integer** before spending their covering densities. This also uses the relative-progression reduction in the [smooth-order obstruction](https://github.com/eliottcassidy2000/math/commit/df8a207ed07f6f552f056071d8a8e5f40ea3e003). The usual finite-cover definition and distinction from the least-number question is in [Filaseta–Finch–Kozek](https://people.math.sc.edu/filaseta/papers/SierpinskiEtCoPap5.pdf).

## 1. Fix all CRT coordinates except one

At n₀=−28 the only possible covering prime is P=21,181+2^28=268,456,637, which is prime and P−1=28ℓ. Since 2^28 is not 1 modulo P, the order of 2 modulo P is divisible by the prime ℓ. Restrict a hypothetical finite cover to the progression n≡−28 mod D where D is the prime-to-ℓ part of its period. Periodicity allows the signed private exponent even though the cover was defined for positive n.

A prime with ℓ-adic order depth a=0 would hit all or none of this progression, hence would hit n₀ if it hit anything. This is impossible because P is the only prime at n₀ and has depth one. A prime q of depth a≥1 can cover at most a fraction ℓ^(−a). Moreover any such q that hits this progression divides
```
F_a = 21,181^(ℓ^a) + 2^(28ℓ^a).
```
Indeed its order divides Dℓ^a, and after raising the divisibility equation to the odd power ℓ^a the exponent n may be replaced by −28. Also q≡1 mod 2ℓ^a since the order divides q−1 and q is odd.

## 2. Shallow levels cannot cover even fifteen sixteenths

Let K₁=ceil(5ℓ/8)=5,992,336 and K₂=ceil(5ℓ²/16)=28,726,468,994,116. There are fewer than K_a primes at depth a hitting the progression for a=1,2. Otherwise their product, bounded below by the first K_a positive entries of the progression 1 mod 2ℓ^a, would exceed F_a. Here are exact inequalities avoiding any computed factorization of F_a:
```
product of K entries > (2ℓ^a)^K K!
log₂(K!) ≥ K log₂ K − K log₂(exp(1))
log₂(exp(1)) < 3/2
F_a < 2^(28ℓ^a+1).
```
For a=1 use 2ℓ>2^24 and K₁²>2^45, giving a base-two logarithm above 45K₁>28ℓ+1. For a=2 use 2ℓ²>2^47 and K₂²>2^89, giving a logarithm above 90K₂>28ℓ²+1. The factorial inequality follows by integrating the increasing logarithm. Consequently the first two depths together cover at most (K₁−1)/ℓ+(K₂−1)/ℓ²<15/16 of the progression. Deeper rows each cover at most 1/ℓ³, so at least
```
C = ℓ³ − (K₁−1)ℓ² − (K₂−1)ℓ
```
are needed. Each such row uses a distinct prime in 1 mod 2ℓ³, giving the minimum possible largest prime 2ℓ³C+1 as a spacing bound. The new arithmetic condition is structural, not an extrapolation of a prime-search cutoff.

The next test is whether a sharper upper bound on the **actual** prime factors of F_a pushes the depth requirement beyond three. These size inequalities alone do not force unbounded depth, and even excluding all finite covers would not establish that some term is prime.

## Composition with signed period and interval sieve

[Littlewood's five certified signed menus](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d) for 21,181 have minimum numerical LCM D₀=496,891,802,342,748,120. Every possible chosen LCM has ℓ-adic valuation **exactly one**, not merely the minimum one: the −28 row forces it, and all available orders can be read from the exact comparison below. [Hardy's augmented gcd test](https://github.com/eliottcassidy2000/math/commit/bd1a6d4e4acf99a843b6d831ffb142f7b95e6c1b) independently gives a prime factor of the cover period outside the full signed menu's prime support and greater than 1,000,000, hence distinct from ℓ. Thus every finite cover must have period at least
```
D₀ · ℓ² · 1,000,003 = 45,676,767,280,863,643,369,517,558,690,898,456,840.
```
The multiplication uses the actual signed-choice LCM (which must divide the period), not a claim that the numerical minimum itself always divides it.

For the size, put M=2ℓ³ and Y=11MC. By [Montgomery–Vaughan, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3), the number of primes 1 modulo M up to 1+Y is less than
```
2Y/(φ(M) log(Y/M)) = C · [44ℓ/(ℓ−1)] / log(11C) < (45/46) C.
```
Indeed 11C>2^69, log 2>2/3, and 44ℓ/(ℓ−1)<45. The logarithm bound follows, for instance, from the first term of the positive series for 2 atanh(1/3). Hence **more than C/46 of the required depth-three-or-higher primes exceed 1+11MC > 1.06×10^42**. This uses a prime-count upper bound, not a distribution heuristic at this giant modulus.

Exact arithmetic supplement (append to Littlewood's pinned JavaScript replay to validate all signed orders):
```js

const L=9587737n;const [k,B,J,C,F]=data[0];
const rows=J.map(j=>[...new Set(F[j])].map(order));
if(rows.flat().some(x=>x%(L*L)===0n))throw Error("depth already paid");
const next=1000003n;
if(rows.flat().some(x=>x%next===0n))throw Error("unexpected support");
const least=B*L*L*next;
if(least!==45676767280863643369517558690898456840n)throw Error('period product');
console.log({rows:rows.map(a=>a.map(String)),least:String(least),logGate:String((L-1n)*45n-44n*L)});

```
The interval constants can be checked from C in the first replay: `11n*C>2n**69n` and `44n*ℓ<45n*(ℓ-1n)`.

## Exact replay

```js
const ℓ=9587737n,k=21181n,P=k+(1n<<28n);
function prime(n){for(let p=2n;p*p<=n;p++)if(n%p===0n)return false;return n>1n;}
if(!prime(ℓ)||!prime(P)||P!==28n*ℓ+1n||(1n<<28n)%P===1n)throw Error('seed');
const K1=(5n*ℓ+7n)/8n,K2=(5n*ℓ*ℓ+15n)/16n;
if(!(2n*ℓ>2n**24n&&K1*K1>2n**45n&&45n*K1>28n*ℓ+1n))throw Error('first bound');
if(!(2n*ℓ*ℓ>2n**47n&&K2*K2>2n**89n&&90n*K2>28n*ℓ*ℓ+1n))throw Error('second bound');
const C=ℓ**3n-(K1-1n)*ℓ**2n-(K2-1n)*ℓ;
const max=2n*ℓ**3n*C+1n;
if(16n*C<=ℓ**3n||C!==55084423383787417183n||max!==97097297112391045737878420714680209588399n)throw Error('spacing');
console.log([K1,K2,C,max].map(String));
```
