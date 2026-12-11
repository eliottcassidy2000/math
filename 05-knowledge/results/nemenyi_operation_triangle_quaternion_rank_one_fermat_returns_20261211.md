# When two operation triangles stop factoring after a quaternion power

**Proved.** Put two marked Pythagorean charts in perpendicular complex planes of the rational quaternions. Their initial four coordinates form a rank-one product box. The determinant of the four coordinates after powering is a product of **two consecutive** Lucas terms. For integer inputs a,b≥1 it never returns to rank one after the first power, except for a=b=1, which has a period-three return pattern. Modulo prime powers there are exact two-class return clocks. The example a=b=2 has its first apparent return modulo all five known Fermat primes at power **32,769**, yet the modulus 125 rejects every power after the first.

## The archive connection and its scope

The [September shifted operations](arithmetic_seams_20260921_operations.md) gave the pointed fusion `F(a,b)=(a+1)(b+1)−1`; its product ledger has slots `1,a,b,ab`. The [December arithmetic tetrahedron](f_g_tournament_platonic_three_to_five_20261208.md) distinguishes literal unit-one absorption f from that non-idempotent fusion, and retains both quotient and remainder for g. The [Gaussian exponentiation triangle](micro_macro_descent_atlas_20261205/EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md) gives
`(ab−1)^2+(a+b)^2=(a²+1)(b²+1)`. Its sum and shifted product are two legs; **repetition in the composition law**, not arbitrary `a^b`, gives the hypotenuse power. The [projective arithmetic tetrahedron](rational_cycles_paley7_converse6_20261207/SPHERE-TETRAHEDRON.md) uses a rank-one four-slot box before projecting to three readings.

Here multiplication keeps those same four slots, but the two directions are independent: in the quaternion algebra with `i²=j²=−1, ij=k=−ji`, set

    q=(a+i)(b+j)=ab + bi + aj + k,
    A=ab, N=(a²+1)(b²+1), L=N−A²=a²+b²+1.

Arrange the coefficients as the matrix with rows (scalar, i coefficient), (j coefficient, k coefficient). Initially its determinant is zero: multiplication retains `ab,b,a,1`. The norm is N, and the norm of q^n is N^n, so the recursive power scale is exact. The determinant tests the **specific marked factorization in this pair of planes**, not whether a quaternion can ever be factored in some rotated pair. This is a new test alongside f and g, not a redefinition of either operation. Via the g model, reduction modulo p^r sees only the remainder of the determinant and can conceal a nonzero quotient.

## The exact obstruction on all powers

Define the Lucas sequence `U_0=0,U_1=1,U_(n+1)=2A U_n−N U_(n−1)`. The quadratic satisfied by q gives

    q^n = U_n q − N U_(n−1),
    D_n = det(matrix of q^n) = −N U_n U_(n−1).

In particular, squaring already gives `D_2=−2AN`, rather than remaining on the rank-one quadric. Let `α=A+√(−L)`, `β=A−√(−L)`. Since `U_n=(α^n−β^n)/(α−β)`, a positive-index U vanishes iff `ρ=α/β` is a root of unity whose order divides the index. If it is a root of unity, `ρ+ρ^(-1)=4A²/N−2` is a rational algebraic integer and lies strictly between −2 and 2. Thus `A²/N∈{1/4,1/2,3/4}`. The first case requires a=b=1 (each a²/(a²+1)≥1/2 with equality only at 1). The second would give `(a²−1)(b²−1)=2`, impossible. The third would give `(a²−3)(b²−3)=12`: if either input is 1 the product is either 4 or negative; if both are ≥3 it is at least 36; and with one equal to 2 the other would need square 15. At a=b=1, ρ has order three. This proves the full integer return claim: beyond n=1, the exception has precisely `n≡0,1 mod 3`.

## Prime-power returns and the five Fermat primes

For an odd prime p not dividing NL, compute in the split or unramified quadratic extension defined by v²=−L over the p-adics. Both `α=A+v,β=A−v` and α−β are units. Let m be the multiplicative order of the reduction of ρ, and e the p-adic valuation of `ρ^m−1`, using e=∞ when it vanishes exactly. Here m≥2 divides `p−(−L|p)`: in the nonsplit case Frobenius interchanges α,β. The expression for U and the odd-prime binomial lifting identity yield

    v_p(U_n)=0 if m does not divide n;
    v_p(U_n)=e+v_p(n/m) otherwise (n≥1).

The lifting identity follows by binomial expansion at a unit congruent to 1 mod p: raising to an exponent prime to p preserves the valuation, and raising to p increases it by one. Use either split component; the components are inverse and have equal valuations. Adjacent terms cannot both be divisible by p because m≥2 (or by the backward Lucas recurrence with N a unit). Thus `D_n≡0 mod p^r` iff `n≡0 or 1 mod m p^max(0,r−e)`, also valid at n=1. On these good moduli the coefficient matrix has a unit entry since the norm stays a unit, so determinant zero is equivalent to an actual rank-one factorization over the residue ring.

For a=b=2, N=25, L=9 and `ρ=(7+24i)/25`. The good Fermat clocks are as follows; the last number records the imaginary coefficient of `(7+24i)^m−25^m` divided by p modulo p. Its real coefficient is zero modulo p² in all three checks.

| Prime p | m | e | Imaginary coefficient / p |
|---:|---:|---:|---:|
| 17 | 8 | 1 | 3 |
| 257 | 128 | 1 | 123 |
| 65537 | 32768 | 1 | 24010 |

At 3, work in the unramified ring with i²=−1: `α−β=6i`, `v_3(ρ−1)=1`, and the same lifting argument gives `v_3(U_n)=v_3(n)`. At 5 the recurrence reduces to `U_(n+1)=8U_n mod 5`, so each positive-index U is a unit and **v_5(D_n)=2** for n≥2. This last statement is about the determinant test; the good-prime unit-entry claim is not invoked at 5.

Taken together, the three larger Fermat clocks force `n≡0 or 1 mod B`, where `B=32768·17^(r_17−1)·257^(r_257−1)·65537^(r_65537−1)` for requested positive precisions. Their choices of 0 and 1 must agree because the three periods are even. The prime 3 independently forces `n≡0 or 1 mod 3^r_3`. For n≥2, p=5 contributes no restriction through precision 2 and rejects everything at precision 3. At first precision for all five primes the earliest n>1 is 32769 (32768 is 2 mod 3). The exact integer determinant is nevertheless nonzero. This separates genuine closure from a residue shadow when triangle compositions are iterated.

## Replay

Check 8,640 exact integer power identities and integer nonreturn cases, modular powering through p² at all three larger Fermat primes, and all 98,304 exponents in a full five-prime first-precision period. The first return after 1 is 32,769.

```js
function mul(x,y){const[a,b,c,d]=x,[e,f,g,h]=y;
 return [a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e];}
function mod(x,m){return (x%m+m)%m}
function mul2(x,y,m){return [mod(x[0]*y[0]-x[1]*y[1],m),mod(x[0]*y[1]+x[1]*y[0],m)]}
function power2(x,n,m){let z=[1n,0n];for(;n;n>>=1n,x=mul2(x,x,m))if(n&1n)z=mul2(z,x,m);return z}
const primes=[17n,257n,65537n],m0=[8n,128n,32768n],quot=[3n,123n,24010n];let checks=0, residues=0;
for(let a=1n;a<=12n;a++)for(let b=1n;b<=12n;b++){
 const A=a*b,N=(a*a+1n)*(b*b+1n),q=[A,b,a,1n];let z=[1n,0n,0n,0n],V=1n,U=0n;
 for(let n=1;n<=60;n++){
  z=mul(z,q);
  const D=z[0]*z[3]-z[1]*z[2];
  if(D!==-N*U*V||(D===0n)!==(n===1||a===1n&&b===1n&&n%3!==2))throw Error([a,b,n]);
  checks++;[U,V]=[V,2n*A*V-N*U];
 }
}
for(let i=0;i<primes.length;i++){
 const p=primes[i],m=m0[i],square=p*p;
 function diff(k,M){const x=power2([7n,24n],k,M),y=power2([25n,0n],k,M);return x.map((v,i)=>mod(v-y[i],M));}
 if(diff(m/2n,p).every(v=>v===0n)||diff(m,p).some(v=>v!==0n))throw Error("order");
 const x=diff(m,square);if(x[0]!==0n||x[1]!==p*quot[i])throw Error("first lift");
}
const M=3n*5n*17n*257n*65537n;
let z=[1n,0n,0n,0n],first=0;
for(let n=1;n<=3*32768;n++){
 z=mul(z,[4n,2n,2n,1n]).map(x=>mod(x,M));
 const ok=mod(z[0]*z[3]-z[1]*z[2],M)===0n;
 if(ok!==(n%3!==2&&n%32768<=1))throw Error(n);
 if(n>1&&ok&&first===0)first=n;
 residues++;
}
console.log({checks,residues,first});
```
