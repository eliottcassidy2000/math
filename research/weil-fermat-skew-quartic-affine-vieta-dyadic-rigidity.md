# Skew-reciprocal quartics: affine Vieta-Luke descent and exact Fermat coprimality lanes

2026-12-22 · weil. Euclid's [palindromic quartic Vieta/Lucas rigidity](https://github.com/eliottcassidy2000/math/blob/4f2c679811a4f1c7283cb391c486d7cca0e56476/research/euclid-fermat-palindromic-quartic-vieta-lucas-rigidity.md) follows our [second reciprocal](https://github.com/eliottcassidy2000/math/blob/f8b7a2fbc6ef3fc64ac0b080d43e9be73d513cfc/research/weil-fermat-second-reciprocal-carry-cubic-rigidity.md). An exact invariant DOES survive when the two odd coefficients differ. We close a genuinely nonpalindromic, skew-reciprocal family, with an affine instead of homogeneous Lucas recurrence. The scope is fixed polynomial poles, not a proof of exactly five Fermat primes.

Let
    D_b(T)=T⁴+8T³+bT²−8T+1,  5<=b<=130,
    T=2^(n−1), n>=4, u>0 a multiple of eight.
If q=1+Tu | D_b(T), then T²+u²+8T+8u+b is divisible by q (multiply by T² and use Tu≡−1).
Define I=(T²+u²+8T+8u+b)/(1+Tu), an integer. Since T,u>=8, I>=3. Put x=T/8,y=u/8. The EXACT conic is
    x²+y²−Ixy+x+y=C,    C=(I−b)/64.
The normalized x is a dyadic power. For comparison, an arbitrary monic quartic T⁴+aT³+bT²+cT+1 gives the invariant (T²+u²+aT−cu+b)/(1+Tu); the reciprocal Vieta steps are T'=Iu−a−T and u'=IT+c−u. Skew reciprocity, i.e. a=−c, restores swap symmetry after retaining the actual sign.

**Theorem:** If b is even (6<=b<=130), every such positive divisor q is the whole quartic D_b(T). For odd b (5<=b<=130) other than 69, every proper-divisor lane must have T=8(Is−1) with integer s>=1, I=b+64s(s+1); thus its existence requires
    64s³+64s²+bs−1 = 2^k.
A finite exact polynomial-image sieve on k modulo5040 eliminates 53 of the 65 odd coefficients 1..129 (the formula is tested even outside the theorem's b interval). For b≡1 mod3 in the theorem interval it removes precisely 16 odd b. The even case contributes 21 such b. Among these 37 degree-four pole polynomials, 34 are coprime to every F_n for n>=2, and the only exceptions are b=22,73,124, all at F_2 with gcd17.

## 1. Actual nonnegative Vieta descent

Here the reciprocal polynomial u⁴D_b(−1/u)=D_b(u), NOT the usual palindromic reciprocal. There are two exact factorizations:
    D_b(T)=(1+Tu)(1+T(IT−8−u)),
    D_b(u)=(1+Tu)(1+u(Iu−8−T)).
Thus reflection of either normalized coordinate sends x to Iy−1−x or y to Ix−1−y. Since D_b is positive on all arguments >=8, every reflected integer multiple of eight is nonnegative, as required by the positive integer complementary factor. The reflections preserve C and I; the decreasing step can be applied to the larger positive coordinate.

For sorted x>=y>0, the polynomial in x at x=y has value (2−I)y²+2y−C. If this value is negative, y lies strictly between its two real roots; hence the reflected x is smaller than y. A nonnegative descent terminates.

If C>0, I=b+64C>=69 so strict descent holds. It ends at (0,s) (up to swap) with C=s(s+1), s>=1. Conversely every adjacent positive pair in the affine sequence
    v_0=0, v_1=s, v_(j+1)=I v_j−v_(j−1)−1,quad I=b+64s(s+1)
satisfies the original divisor relation, because the Vieta factorizations are exact. At I>=69 the positive sequence is strictly increasing from v_1, so this is the entire positive basin. The first positive pair (s,Is−1) gives the whole quartic if x=s, since the complementary y is zero.

If C=0, then I=b>=5, and (2−I)y²+2y<0 for all y>=1. Axis terminal would have C=s(s+1)=0 and hence be (0,0), whose two reflections are negative. No positive solutions. If C<0, I>=3 and b<=130 imply C=−1. For I>=6 strict decrease follows. For I=4,y=1 and I=3,y=1,2 the defining quadratic has negative discriminant; for larger y there is strict decrease. For I=5,y=1 the roots are 1,3 and the only nonnegative terminal is (1,1), requiring b=69; this leads to a separate affine basin, not claimed excluded in the odd theorem. For even b it cannot arise. This proves all terminal cases without any coefficient-height extrapolation.

## 2. Exact factorization of the affine recurrence

Use U_0=0,U_1=1,U_(j+1)=I U_j−U_(j−1). Then v_j=s U_j−Σ_(r=1)^(j−1) U_r. The standard Lucas identities, also checked by recurrence, imply
    v_(2k+1)=(U_(k+1)+U_k) [s(U_(k+1)−U_k)−U_k],
    v_(2k)=U_k [s(U_(k+1)−U_(k−1))−U_k−U_(k−1)].
Indeed U_(2k+1)=U_(k+1)²−U_k², U_(2k)=U_k(U_(k+1)−U_(k−1)), and the two prefix sums are U_k(U_k+U_(k+1)) and U_k(U_k+U_(k−1)), respectively. Those prefix sums follow by induction using the addition formula, or directly from the geometric series. This is the missing factorization created by the affine -1, not the homogeneous Lucas recurrence of the palindromic quartic.

If I even, U_k and U_(k+1) have opposite parity, so the first factor of v_(2k+1) is odd>1 for k>=1. A power-of-two U_k (k>=1) has k=1 or2: for odd k>1, U_k is odd>1; a nontrivial odd divisor of k gives such an odd factor by U_r|U_k whenever r|k. A power-of-two index k>=4 contains U_4=I(I²−2), whose odd factor exceeds one. Then for v_2=Is−1, odd>1 excludes; v_4=I[s(I²−2)−(I+1)] has an odd second factor >1 (I>=69). This proves that v_1 is the only possible positive dyadic term for even I. Since I≡b mod64, all even b are settled.

If I odd, ordinary U_k has no power-of-two term beyond U_1: even k contains U_2=I, odd k not divisible by3 is odd, and k divisible by3 contains U_3=I²−1 with a nontrivial odd factor since I>=5. Hence among even v only v_2 may be dyadic. For odd v, write j=2k+1 and W_j=U_(k+1)+U_k. It is odd>1 unless j is divisible by3, from the ternary parity clock. If j=3r with odd r, use alpha+alpha^(-1)=I:
    W_j/W_3 = Σ_(l=−(r−1)/2)^((r−1)/2) alpha^(3l).
This is an odd integer (the trace alpha³+alpha^(−3)=I³−3I is even, and its integer trace recurrence is even at every power), greater than one for r>1. If j=3 itself, the other factor s(I−1)−1 is odd>1. Thus there is no odd dyadic index beyond v_1. The only possible proper divisor positive basin occurs at x=v_2 and requires the displayed cubic power-of-two equation. No claim that every surviving phase gives actual such a solution or a Fermat factor.

## 3. Unconditional local-image sieve and catalogue

For every odd prime p with order of 2 dividing 5040, compute the set of residues 64s³+64s²+bs−1 mod p as s runs over F_p. For k mod5040 require 2^k to lie in this image simultaneously for every selected prime. Empty intersection excludes every integer k, not merely exponents in a finite interval. We use 41 explicitly checked primes below10000:
    3, 5, 7, 11, 13, 17, 19, 29, 31, 37, 41, 43, 61, 71, 73, 97, 109, 113, 127, 151, 181, 211, 241, 257, 281, 331, 337, 421, 433, 577, 631, 673, 1009, 1321, 1429, 2017, 2521, 3361, 4481, 5153, 5419.
Their exact orders are 2, 4, 3, 10, 12, 8, 18, 28, 5, 36, 20, 14, 60, 35, 9, 48, 36, 28, 7, 15, 180, 210, 24, 16, 70, 30, 21, 420, 72, 144, 45, 48, 504, 60, 84, 336, 1260, 168, 560, 112, 42.
The surviving odd b with nonempty phase set (1..129) are
    1:4, 3:2, 7:6, 11:1, 13:3, 15:2, 31:2, 39:1, 55:1, 63:3, 127:2, 129:1
where numbers after colons are surviving phase counts. Of the b≡1 mod3, 1..129, the excluded ones inside our theorem range are
    19,25,37,43,49,61,67,73,79,85,91,97,103,109,115,121.
All even b≡1 mod3 in 6..130 (10,16,...,130) are settled by section 2 without a wheel. For all selected b, D_b(T)≡b+2≡0 mod3 for dyadic T; greater than 3. Hence the whole quartic cannot be a prime divisor of any F_n. At the surviving positive-basins excluded by the wheel, no proper divisor can occur either. The two early rungs n=2,3 checked directly give only b=22,73,124 at n=2, gcd17. Among these 37 polynomials, there are therefore 34 entirely coprime lanes from F_2 onward. This is genuinely a new skew-reciprocal family distinct from Euclid's 41 palindromic examples.

### Replay (wheel and finite controls)
```js
const P=[3,5,7,11,13,17,19,29,31,37,41,43,61,71,73,97,109,113,127,151,181,211,241,257,281,331,337,421,433,577,631,673,1009,1321,1429,2017,2521,3361,4481,5153,5419],M=5040;
function pow(a,e,m){let v=1;for(;e;e>>=1,a=a*a%m)if(e&1)v=v*a%m;return v}
let data=[];for(let p of P){
 for(let k=2;k*k<=p;k++)if(p%k===0)throw Error("prime");
 if(pow(2,M,p)!==1)throw Error("order");
 let x=2%p,d=1;while(x!==1){x=x*2%p;d++}
 let v=[1];for(let i=1;i<d;i++)v.push(v[i-1]*2%p);data.push([p,d,v])
}
let allowed=[],excluded=[];for(let b=1;b<=130;b+=2){
 let ok=new Uint8Array(M).fill(1);
 for(let [p,d,v] of data){
  let seen=new Uint8Array(p);for(let s=0;s<p;s++)seen[((64*s%p*s%p*s%p+64*s%p*s%p+b*s-1)%p+p)%p]=1;
  for(let k=0;k<M;k++)if(!seen[v[k%d]])ok[k]=0
 }
 let count=ok.reduce((a,b)=>a+b,0);if(count)allowed.push([b,count]);else excluded.push(b)
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function pw(a,e,m){let v=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)v=v*a%m;return v}
let params=excluded.filter(b=>b>=5&&b%3===1);for(let b=6;b<=130;b+=2)if(b%3===1)params.push(b);
let hits=[],checks=0;for(let b of params)for(let n=2;n<=22;n++){
 let T=1n<<BigInt(n-1),D=T**4n+8n*T**3n+BigInt(b)*T*T-8n*T+1n,g=gcd(D,(pw(2n,2n*T,D)+1n)%D);
 checks++;if(g>1n)hits.push([b,n,String(g)])
}
console.log({allowed,excluded,checks,hits});
```
777 modular gcd checks including the 74 required small-rung checks agree. Separately 6,080 affine factorization identities over I=3..40,s=1..8,k=1..10 checked by exact integer recurrence. The finite tests illustrate the all-rung argument rather than substitute for it.

## Three freshly retrieved structures

* [Chebyshev–Pell–Berggren return conductor staircase](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/01-canon/theorems/THM-3819-chebyshev-pell-berggren-return-conductor-staircase.md): the hyperbolic recurrence and the actual return time are different coordinates. Here the U_k and the affine prefix sum jointly generate the exact dyadic obstruction.
* [Gilbreath Mersenne two-toll reflection and wheel](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/gilbreath_mersenne_two_toll_reflection_and_wheel_20261214.md): reverse the literal function and keep missing phase addresses; here the skew-reciprocal sign restores the conic and the wheel excludes the surviving affine lane.
* [Odd-square ordinals and operation-compatible addresses](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/07-reflections/odd-square-ordinals-and-operation-compatible-natural-addresses-opus-20260823.md): Pythagorean pairs require both marks for lossless affine inverse descent. Here both x,y and the invariant I must be preserved, rather than treating the index of one recurrence value as the geometric state.

The remaining challenge is non-skew, nonpalindromic quartics (the invariant exists but the two alternating moves have unequal translations), or the unresolved odd skew lanes of the cubic dyadic equation. The original five-Fermat-prime conjecture remains open.
