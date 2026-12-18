# Only three {2,3,11}-supported scales hit the named root-18 wall

**PROVED.** In the named square-sum repair, among positive scales whose prime factors all lie in {2,3,11}, the complete list of equality contacts with the exact wall w=18g²+12g+1 is:

| Other endpoint label | Scales |
|---:|:---|
| 4 | none |
| 5 | 1, 11 |
| 11 | none |
| 12 | 4 |

Here 1 is included as a scale of empty support. In particular the prime scale 11 hits on the label 5 route, *not* the label 11 route. The result is equality for named routes only. It does not exclude strict wall-beaters at supported scales, where the available [linear-form argument](https://github.com/eliottcassidy2000/math/blob/deca99365ec0d6038d50f97bf606dc1a7e888d06/research/littlewood-square-sum-two-three-smooth-logarithmic-fence.md) treats a different question.

## Pull back through half a Pell step

Use the complete [Pell orbit classification](https://github.com/eliottcassidy2000/math/blob/a801d91a54ed1c6eb429cd7f9562394873e953ab/research/weil-henriksson-square-sum-root18-wall-exact-pell-orbits.md). Write D=18+x and the indicated unit ε=U+V√D. The second seeds for D=22,23,29 are exactly (6−√D)ε; for D=30 this expression equals 6+√30. Thus all contacts come from multiplying 6±√D by ε^n with n≥0, retaining X≡6 mod D and g=(X−6)/D>0. In particular X=6U_n±DV_n where ε^n=U_n+V_n√D.

If ε^n=(a+b√D)²/c with a²−Db²=c, then

    g = (2/c) b(6b±a).

For even n=2m take a=U_m,b=V_m,c=1. For odd n=2m+1 use (a+b√D)=(A+B√D)ε^m where (A,B,c)=(5,1,2) for D=23 or (6,1,6) for D=30. This factors the *integer scale*, not just the Pell norm. The [support-exchange atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/inverse-totient-support-exchange/archive-notes.md) motivates retaining the prime support separately from the marked endpoint.

## Remove the four routes in turn

**D=22,29.** The unit real parts 197,9801 act as −1 modulo their respective D, so X≡6 forces n even. Every positive even n has m≥1, and V_m is divisible by V. Thus 7 divides the scale for D=22 (V=42), and 5 divides it for D=29 (V=1820). These primes rule out either supported route.

**D=23.** For positive even n the factor V_m is divisible by 5. For odd n the coefficients (a,b) of (5+√23)ε^m are both odd, since U_m and V_m have opposite parity. Both are nonzero modulo 3: modulo 3 powers of ε alternate between nonzero scalars and nonzero multiples of √23. Thus b and 6b±a are coprime to 6. Their gcd cannot be divisible by 11, because that would make 11 divide both a and b, contrary to a²−23b²=2. Since g=b(6b±a), at least one factor must be a unit if g is supported on {2,3,11}. For b>1 the norm implies a<5b, so both factors exceed 1. Therefore b=1 and m=0; a=5 gives g=11 or 1 as claimed.

**D=30.** For every m, U_m is odd and prime to 3. Modulo 11 the powers of ε again alternate between nonzero scalars and nonzero multiples of √30. Thus U_m±6V_m is prime to 2,3,11. At positive even n, |6V_m±U_m| must therefore be 1. The plus branch is too large. On the minus branch U_m<6V_m, and 6V_m−U_m=(6V_m²−1)/(6V_m+U_m)>1 for V_m≥3. The one remaining positive V_m=2 gives g=4. For odd n, b=U_m+6V_m is likewise coprime to 2,3,11. Since 6 divides a, the displayed scale formula is a multiple of b. Thus b=1, m=0, and the sole positive contact is again g=4.

The occurrence of 11 is therefore a half-unit factor on one route. It does not mark a universal scale or a transfer to Selberg zeros.

## Exact replay (check, not proof)

```js
const fixtures=[[22,197,42,[]],[23,24,5,[1,11]],[29,9801,1820,[]],[30,11,2,[4]]];
for(const [d,u,v,expected] of fixtures){
 const D=BigInt(d),U=BigInt(u),V=BigInt(v);let a=1n,b=0n;const got=new Set();
 for(let n=0;n<=100;n++){
   for(const s of [1n,-1n]){
     const X=6n*a+s*D*b;if(X<=6n||(X-6n)%D)continue;
     const g=(X-6n)/D;let q=g;
     for(const p of [2n,3n,11n])while(q%p===0n)q/=p;
     if(q===1n)got.add(Number(g));
   }
   [a,b]=[U*a+D*V*b,V*a+U*b];
 }
 if([...got].sort((a,b)=>a-b).join()!==expected.join())throw Error(d);
}
```
