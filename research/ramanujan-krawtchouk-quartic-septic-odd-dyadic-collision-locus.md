# Exact joint dyadic collision locus of the quartic and septic shell ratios

Extend the [odd 1-mod-8 isometries](https://github.com/eliottcassidy2000/math/blob/729514c27300eb0ab9ed8506f992658650461ca8/research/krawtchouk-quartic-septic-dyadic-shell-isometries.md). For odd dimension m, let U=u² range over 1+8 Z_2; write Q=P_4/P_0 and R=P_7/P_1 after canceling the same unknown amplitude. **The pair (Q,R) is injective on this entire 2-adic disk except when m≡3 mod 64, when there is exactly one two-element fiber. Nevertheless the pair identifies every actual odd squared shell address for every m≥7.** Exact ratios are assumed; this does not calibrate an unrelated scale or recover the sign of u.

## Three easy octal classes and the genuine fold

The quartic secant for Q has factor U+V−6m+8. It equals 4 mod 8 if m≡1 or 5 mod 8, so Q alone is a normalized dyadic isometry there with loss five bits on z=(U−1)/8. The septic secant for R is

    (U+V)²−UV−(21m−70)(U+V)+105m²−630m+784.

It equals 8 mod 16 if m≡1 or 7 mod 8, so R alone is a normalized dyadic isometry on those classes, with loss six bits on z. This follows by substituting U,V≡1 or 9 mod 16. In particular 5 and 7 mod 8 take different single-ratio routes to recovery.

It remains to treat m≡3 mod 8. Set c=(3m−5)/4, an odd integer. Here

    Q(1+8z)−Q(1) = 64 z(z−c).

A distinct quartic alias is exactly z' = c−z, so it exchanges the two parity classes. On each parity class, after parametrizing z=2x+epsilon, the map (Q−Q(1))/128 is a bijective isometry in x: its secant divided by x−x' is z+z'−c, an odd unit. Thus the quartic alone covers its output disk twice, and either a parity mark or the septic usually chooses between the two lifts.

## Exact surviving aliases

On a quartic alias U+V=6m−8, the septic secant factor reduces to

    3(m−3)(5m−33) − 64 z(c−z).

Since c is odd, z(c−z) is always even. Also v_2(5m−33)=1. If v_2(m−3) is 3, 4 or 5, the factor is nonzero and the reflected candidates' raw septic responses differ at exact valuation v_2(m−3)+4. If m≡3 mod 64, the equation

    z(c−z) = 3(m−3)(5m−33)/64

has exactly one solution of each parity, because z(c−z)/2 is bijective on each parity class. Those two distinct lifts are reflections and form precisely the single exceptional pair. There are no other collisions.

For actual signed integer shell addresses U and V, the exceptional pair would obey

    U+V=6m−8,       UV=15m²−138m+288.

The discriminant is −8(3m²−57m+136), strictly negative for m≥17. For odd 7≤m<17 there is no exceptional octal class modulo 64. Thus actual squared addresses are always distinguished. The apparent local blindness is not real even before any restriction to triangular dimensions.

## First nontrivial marked tournament example

For m=binom(t,2), the exceptional residue m≡3 mod 64 requires t≡3 or 126 mod 128. The first admissible triangular dimension m≥7 is 7875 (t=126, tournament order 127). Its exceptional z pair modulo 1024 is 370 and 415; hence the squared addresses are 2961 and 3321 modulo 8192. Both lift as 2-adic squares but cannot be actual real squared addresses in a joint collision.

This is a concrete continuation of the [marked shell versus forgetting comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/0223aa4ceebeb79c6a3c979da9d7a2c7996678d6/abstract-concepts/strict-gilbreath-krawtchouk-shells-and-triangular-pell.md). The parity bit is a true branch mark, not an extra precision digit on one branch. No prime-wall conclusion is claimed.

```js
const M=(x,m)=>(x%m+m)%m;
for(let m=1;m<16;m+=2)for(const U of [1,9])for(const V of [1,9]){
 if(m%4===1&&M(U+V-6*m+8,8)!==4)throw Error("quartic");
 const H=U+V;
 if([1,7].includes(m%8)&&M(H*H-U*V-(21*m-70)*H+105*m*m-630*m+784,16)!==8)throw Error("septic");
}
const a=[];
for(let t=0;t<128;t++)if(t*(t-1)/2%64===3)a.push(t);
if(a.join()!=="3,126")throw Error("triangular");
for(const [m,w] of [[67n,"259,814"],[7875n,"370,415"]]){
 const c=(3n*m-5n)/4n,T=3n*(m-3n)*(5n*m-33n)/64n,A=[];
 for(let z=0n;z<1024n;z++)if((z*(c-z)-T)%1024n===0n)A.push(z);
 if(A.join()!==w)throw Error("blind pair");
}
```


## A quintic replacement removes the local exception

Let F(U)=P_5(u)/u=U²−(10m−20)U+15m²−50m+24. On any quartic alias its secant factor is U+V−(10m−20)=−4(m−3). Hence (Q,F) is injective on the full odd squared disk for every odd integral m≥7. At the exceptional quartic–septic pair the quintic exposes a difference at valuation v_2(m−3)+5. The even sextic separates it two bits later: subtract the septic secant from the sextic secant, using U+V=6m−8, to get −24(m−3)(m−5), then multiply by U−V of valuation 3. This is normalized precision, not the number of physical reports; quintic injectivity does not imply that the quintic never vanishes.
