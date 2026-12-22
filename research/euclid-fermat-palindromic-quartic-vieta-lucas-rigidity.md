# Fermat polynomial-pole quartic rigidity by an invariant Vieta descent

2026-12-22. Follows [Weil's second reciprocal and cubic theorem](https://github.com/eliottcassidy2000/math/blob/f8b7a2fbc6ef3fc64ac0b080d43e9be73d513cfc/research/weil-fermat-second-reciprocal-carry-cubic-rigidity.md). Instead of a generic second or third size bound, an exact invariant closes a special quartic family.

Put T=2^(n−1), F_n=2^(2T)+1. For n≥4 a prime divisor q of F_n has q=1+uT, u a positive multiple of eight, by the classical Fermat factor rule (order 2^(n+1) and 2 a quadratic residue). Consider D_b(X)=X^4+bX²+1 for integer b≥1, b≠2.

**Theorem.** For 1≤b≤130, b≠2, T a power of two at least eight, and any positive integer u divisible by eight such that q=1+Tu divides D_b(T), either q=D_b(T), or one of exactly six exceptional proper cases occurs:
    b=64, T=1024: u=8 or 131064.
    b=67, T=8: u=8 or 16.
    b=67, T=16: u=8 or 40.
All six satisfy the divisor condition. Of these six only (b,T,u)=(67,16,40) gives a prime divisor of F_n, namely 641 at n=5. No primality is assumed in the rest of the proof.

## 1. Exact reciprocal invariant

The identity Tu≡−1 mod q and invertibility of T give
    I=(T²+u²+b)/(1+Tu) integral,
because multiplication of the numerator by T² modulo q gives D_b(T). We have I≥3: I>1 from T,u≥8; I=2 would imply (T−u)²=2−b, impossible for b≥3 and also b=1 because T,u divisible by eight. Put g=gcd(T,u), X=T/g, Y=u/g, so g is a power of two, g≥8 and X is a power of two. Then
    X²+Y²−I XY=C=(I−b)/g²,
with gcd(X,Y)=1 and C integral. Swapping coordinates or replacing the larger coordinate x by Ix_small−x preserves C and gcd. This is the literal conic behind both reciprocal quotients. In particular no generic root-separation estimate is needed.

## 2. Positive C: the complete Lucas basin

Sort a positive pair x≥y. The other root z=Iy−x has product xz=y²−C. At x=y the defining quadratic has value (2−I)y²−C<0, so z<y<x whenever z>0. A negative z would give x≥Iy+1 and C=x(x−Iy)+y²≥I+2, whereas C=(I−b)/g²<I. Hence z cannot be negative. Repeated Vieta descent terminates at (1,0), since gcd is one; then C=1, I=b+g².

Reversing the moves gives precisely adjacent terms of U_0=0,U_1=1,U_(j+1)=I U_j−U_(j−1). This is the entire normalized basin, including swapping. Here I≥65. The only positive powers of two in U are U_1=1, and possibly U_2=I if I is itself a power of two. To see this, U_r divides U_s whenever r divides s (by the standard recurrence matrix identity, or the difference-of-powers formula). If I is even, odd-index terms beyond U_1 are odd and greater than one; any index with an odd divisor≥3 is impossible. At a power-of-two index≥4, U_4=I(I²−2) divides the value, and I²−2 has an odd factor for I≥4. If I is odd, any even index contains odd factor U_2=I; odd indices not divisible by 3 have odd values, and indices divisible by 3 contain U_3=I²−1, which has an odd factor since I>=5 (I−1 and I+1 cannot both be powers of two unless I=3).

If X=U_1, then T=g, u=gI (the other positive neighbor), giving q=D_b(T). If X=U_2=I, then T=gI, u=g or g(I²−1). This requires I=g²+b a power of two. For b≤130 and g≥8, the only possibility is g=8,b=64,I=128: if g≥16 then 0<b<g², and for g=8 the powers immediately above 64 are128 and256. This gives exactly the two b64 exceptions. This part applies to arbitrary b>0 without the range assumption, provided C>0.

## 3. Zero and negative C

C=0 is impossible: with positive pair and I≥3, the other Vieta root is positive and strictly smaller than y (product y² and evaluation at y negative), yielding an infinite descent.

If C<0, the range b≤130 gives 0<b−I≤127, so with g≥8 the only possibility is C=−1,g=8. The other root z is positive, since xz=y²+1. At y the quadratic has value (2−I)y²+1, strictly negative unless I=3,y=1. Therefore positive descent can terminate only at I=3 with smallest coordinate 1, roots 1 and 2. This forces b=67. Reverse recurrence gives the normalized sequence 1,1,2,5,13,34,..., i.e. Fibonacci odd-index terms (plus a duplicate initial 1). Its only powers of two are 1 and 2. Indeed F_j mod2 has period3. At odd j=3r, r odd, F_(3r)=F_r(5F_r²−3); for r≥3 either F_r is odd and >1, or the second factor is odd and >1. The case r=1 gives 2. Hence T=8 or16. The adjacent terms yield exactly u=8,16 at T8, and u=8,40 at T16.

The b64 exceptions yield q=8193=3·2731 and q=134209537=7·11·347·5023. The b67 exceptions yield q=65,129,129,641. The last is prime and divides F_5 as modular exponentiation shows; no other exceptions are prime. This completes the theorem.

## 4. An all-rung gcd catalogue

For b=1,4,7,...,130 (44 coefficient values), D_b(T) is always divisible by three and greater than three since T is a power of two. Thus the whole-poly branch cannot be a shared **prime**. The only proper prime lane at n≥4 in this coefficient class was b=67 at n=5, and its gcd there is641 (D=641·129; F5 coprime to 129 by direct modular check). At n=2, T=2, D=17+4b, gcd17 iff b is 34 or85 in this coefficient class. At n=3, T=4, D=257+16b, gcd1 for 1≤b≤130. Therefore 41 of these 44 distinct quartics are coprime to EVERY F_n for n≥2; the three exceptions hit only their one stated rung. This is a complete fixed-pole family exclusion, not the assertion that every candidate Fermat factor belongs to such a polynomial.

The all-range positive-C result also gives a useful necessary gate for a proper factor at arbitrary b: either gcd(T,u)²≤b−3 (a negative C lane), or b+g² is a power of two and T=g(b+g²), with the two explicit neighboring u formulas. In the positive-C case there is no other proper-factor lane.

## 5. Exact replay

924 gcds n=2…22 and b=1 mod3 through130 agree, and 4,956,939 proper divisible-by-eight candidate u values at T=8,16,32,64, 1≤b≤130 except2, give exactly the four b67 small cases. The two b64 large exceptions are checked separately. Independent exact code:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function pow(a,e,m){let v=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)v=v*a%m;return v}
let hits=[],checks=0;for(let b=1;b<=130;b+=3)for(let n=2;n<=22;n++){let T=1n<<BigInt(n-1),D=T**4n+BigInt(b)*T*T+1n,g=gcd(D,(pow(2n,2n*T,D)+1n)%D);checks++;if(g>1n)hits.push([b,n,String(g)])}
let proper=[],tested=0;for(let b=1;b<=130;b++)if(b!==2)for(let T of [8,16,32,64]){let D=T**4+b*T*T+1;for(let u=8;u*T+1<D;u+=8){tested++;if(D%(u*T+1)===0)proper.push([b,T,u])}}
let T=1024n,D=T**4n+64n*T*T+1n,exception=[8n,131064n].map(u=>{let q=1n+T*u;return [String(q),String(D/q),String((pow(2n,2n*T,q)+1n)%q)]});
console.log({checks,hits,tested,proper,exception});
```

## Three source mechanisms

- [October reciprocal Lucas carriers / Ramanujan surds](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/reciprocal_lucas_carriers_20261028/MODULAR.md) preserves the trace and norm before taking powers; our trace I is an exact integer and the norm-one recurrence is the full descent basin.
- [Discriminant-23 marked Farey descent](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/first-25-farey-discriminant-23-local-global-class-bit.md) distinguishes two true descent basins that share local form data. Here C=1 versus C=−1 similarly decides the Lucas versus Fibonacci basin.
- [Fermat square-offset height and dyadic wheel obstruction](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/fermat-square-offset-gap-and-growing-wheel-obstruction.md) eliminates one marked power-of-two lane but warns that it is not a factor guarantee; here dyadic gcd is the mark that closes the reciprocal quartic.
- The [abstract axis/gcd reciprocal collision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-gcd-gap-and-reciprocal-collision-sieve.md) supplied the key separation between a marked gcd and the reciprocal equation. Weil's second reciprocal led to this special invariant rather than another loose height exponent.

Next: for general b, enumerate the small negative C terminal basins and identify which survive power-of-two terms. A genuinely nonpalindromic quartic loses the invariant I and needs a different mechanism. No proof of exactly five Fermat primes.
