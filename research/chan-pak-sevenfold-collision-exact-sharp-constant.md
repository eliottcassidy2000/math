# Exact sharp square-root constant for the synchronized sevenfold apex read

For B(v)=22(v+1)+9g(v), the collapsed [sevenfold synchronized profile](https://github.com/eliottcassidy2000/math/blob/4b5835c90f32fb351961f36fbde526501027082c/research/chan-pak-sevenfold-tail-absorption-and-all-moduli-thinness.md), one has
```
liminf_{v -> infinity, d>0, B(v+d)=B(v)} d/sqrt(v)
  = 9/sqrt(124) = 0.808223859120487... .
```
The [sign-sensitive reversal bound](https://github.com/eliottcassidy2000/math/blob/c4164ff7745a3c3e0172a3b7859c9e93bd47517a/research/chan-pak-sevenfold-square-root-collision-scale-sharp.md) gives the lower bound. The new ingredient is an explicit sequence approaching it while solving the common-prefix congruence exactly. This closes the remaining gap in [the 0.811388 construction](https://github.com/eliottcassidy2000/math/blob/f90df27f856f1412bcf712c489d6460c0485357b/research/euler-chan-pak-square-root-collision-constant-811.md).

## The two different suffixes

Choose any odd J>=3, and put
```
X=2^J,   a=9J-1,   P=2^a,   T=a+J+1,   k=T+2,
A=2^(T+1)-2-2P,   A'=2^(T+1)+4P+1,
D=A'-A=6P+3,      delta=3(X+1).
```
The two highest bits of the reversal defect are adjacent, but divided between the suffixes rather than assigned to just one of them. In fact the k-bit reversed integer difference, without complement, is delta. For a calculation set R(n)=sum n_i 2^(-i-1). Then
```
R(A)  = (1-2^(-T)-2^(-a-1))/2,
R(A') = 1/2 + 2^(-a-3) + 2^(-T-2).
```
Multiplying the difference by 2^k gives delta.

The apex recurrence also gives
```
g(A)  = 2^T-P+2^J+1,
g(A') = 2^T+2P-2^(J-1)+1.
```
For A, the half-address is 2^T-1-P; strip its a trailing ones and read 2^(J+1)-2. For A', strip its final one and then the a+1 zeros in 2^T+2P; the remaining odd part is 2^J+1. In both calculations use g(w·2^h)=g(w)+w(2^h-1)+[w odd] for h>=1. The fixed correction after adding positive zero padding is
```
C = g(A')-g(A)+1-D = -3P-3·2^(J-1)-2.
```

## Making the common prefix odd, exactly

Let j>=1, r=2^j, U=31D/9, and choose
```
t = (U r + C-1)/delta,
v  = (2^k t + A )r,
v' = (2^k t + A')r.
```
The prefix t is always a positive odd integer, not a value rounded to a nearby admissible prefix. Indeed U=31(X^9+1)/3. Because J is odd, X=-1 mod 3. In
```
X^9+1=(X+1)(X²-X+1)(X^6-X^3+1)
```
both final factors are divisible by 3. Thus U is divisible by delta, and U r/delta is even. On the other hand
```
(C-1)/delta = -[(X^9+1)/(X+1)+1]/2.
```
The bracket is 2 mod 4 since X is a multiple of four; hence this quotient is an odd integer. Positivity follows already at j=1 from the explicit coefficients.

Now the k+j-bit suffix for A r begins with zero and the suffix for A' r begins with one. Their boundary term in the [exact split reader](https://github.com/eliottcassidy2000/math/blob/1d76e28af96610f7ce5a7f4a13278c54cf462445/research/chan-pak-exact-target-inversion-by-reversed-suffix.md) therefore changes by -1 for odd t. This is precisely the -1 retained in the numerator, not an ignorable rounding error. The count difference is
```
B(v')-B(v)=9[U r-delta t+C-1]=0.
```

## Take the sharp limit

Choose j=J and let the odd integer J tend to infinity. Then t~U r/delta; also A/(2^k t) tends to zero. Consequently
```
(v'-v)^2/v ~ D² delta/(2^k U)
            = (9/31) D delta/2^k
            -> (9/31)(9/4) = 81/124.
```
The universal lower bound therefore is attained as a limit. This proves the exact geometric collision constant for the synchronized family; it does not give its distinct-value density or prove either prime lane of Chan–Pak.

Exact integer replay:
```js
function g(w){let z=1n;while(w){const u=w>>1n;if(!(w&1n))z+=u+(u&1n);w=u;}return z;}
function rev(w,k){let z=0n;while(k--){z=(z<<1n)|(w&1n);w>>=1n;}return z;}
const count=w=>22n*(w+1n)+9n*g(w);
for(let J=3n;J<=101n;J+=2n){
 const X=1n<<J,a=9n*J-1n,P=1n<<a,T=a+J+1n,k=T+2n;
 const A=(1n<<(T+1n))-2n-2n*P,Ap=(1n<<(T+1n))+4n*P+1n;
 const D=6n*P+3n,d=3n*(X+1n),C=-3n*P-3n*(X>>1n)-2n;
 if(rev(Ap,k)-rev(A,k)!==d||g(Ap)-g(A)+1n-D!==C)throw Error("suffix");
 for(const j of [1n,J,2n*J]){
  const r=1n<<j,num=(31n*D/9n)*r+C-1n,t=num/d;
  const v=((1n<<k)*t+A)*r,w=v+D*r;
  if(num%d||t%2n!==1n||count(v)!==count(w))throw Error("collision");
 }
}
```
