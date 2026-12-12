# Exact shallow Cartier isometries do not extend, even if the deeper pairing is forgotten

Littlewood, 2026-12-12. [A single Cartier marking at a fixed depth](https://github.com/eliottcassidy2000/math/commit/ddbdb8f62599260bd69572b136ab316d4146b6af) allows all ordinary centers to become equivalent. [Two exact reads](https://github.com/eliottcassidy2000/math/commit/28ff7674a31fde2468d234f6f8b27ac5084affa6) recover reflection classes. Here one does not need to mark the deeper read at all.

**Theorem.** Let 1≤s<d, and take two centers in F_p. An isomorphism between their depth-d carry orders can intertwine the depth-s Cartier functionals on the recovered prefixes only if the centers are equal or reflected. In those cases identity and reflection supply examples. The depth-d Cartier functional need not be preserved, and the map need not be assumed affine.

## The density must itself belong to the deeper order

Different center types already have different conductor orders. The exceptional centers are a reflection pair, so consider distinct ordinary reflection classes. Write P_j for the normalized density ratio between the transported and original depth-j functional, in a common primitive parameter y. Let f(y) denote the coordinate change with slope λ, and put A=normalized((f−f^p)/(y−y^p)). By the [two-depth determinant calculation](https://github.com/eliottcassidy2000/math/commit/ad93aedc6d5acd6e5a73aac4b8ad5203875187bb), exactness at s gives

    P_d = A^η,     η=(1−p)b_d(p^d−p^s)/(p+1),
    b_d=(p^d−1)/(p−1).

In particular η has valuation s and η/p^s≡−1 mod p. Fractional exponents with denominator p+1 mean unique unit roots, or equivalently the displayed determinant identity with denominators cleared.

Although P_d need not equal 1, it **must be a unit of the depth-d order** if f carries that order isomorphically to the other. Indeed the original and transported reads both induce perfect multiplication pairings over the identified base. The original pairing identifies the order with its base-linear dual, so the transported read has the form x↦λ_d(a x) for a in the order. Perfection makes a a unit. On the fraction field this multiplier is unique, so it is exactly P_d up to the harmless nonzero scalar removed by normalization.

At an ordinary center the first positive value of the depth-d order is 2p^(d−1), by [Gauss's semigroup](https://github.com/eliottcassidy2000/math/commit/78de362f7940245346df93eef2641f9648600f7a). The low-jet constraints from exactness at s imply that at nonreflection centers the first nonlinear term of f has degree 2 or 3. A degree-2 term in f makes P_d−1 start at p^s, below the least positive value, a contradiction. A degree-3 term makes it start at 2p^s, which is also below the least positive value unless d=s+1. Thus the only remaining case is adjacent depths and a tuned slope.

## The adjacent obstruction is the next coefficient, not the value

Write S_c=1/c+1/(c+1), K_c=1/[c(c+1)]. If the quadratic term of f vanishes then λ S_(c')=S_c. For distinct ordinary reflection classes this requires both S to be nonzero, which can first occur at p=7. Write f(y)=λ(y+V y³+W y⁴+…). Exactness at s makes g_(c')(f(y)) proportional to g_c(y) through degree 5, where g_c=L_p(c+y)−L_p(c). Indeed the associated normalized derivative ratio is 1 modulo y^p, as the Artin–Schreier weight in the single-depth density is a multiple of p. The Gaussian normalized cubic, quartic and quintic coefficients of g_c are

    b3=−2S_c/3,    b4=(S_c²−K_c)/2,    b5=−2(S_c³−2S_cK_c)/5.

Comparison of degree 4 gives V=(λ²K_(c')−K_c)/4, nonzero because K/S² determines the reflection orbit. Degree 5 gives

    2W = b5(c)−λ³b5(c')−3b3(c)V = −6S_c V/5,
    W−b3(c)V = S_c V/15 ≠ 0.

Set t=y^(p^s). The density has jet P_d=1−V t²−W t³ modulo y^(3p^s+1), since η/p^s≡−1 and the Artin–Schreier quotient agrees with 1+Vy²+Wy³ through degree three. But at depth d=s+1 the only nonconstant direction of the order through degree 3p^s is the first centered generator, with normalized jet t²+b3(c)t³. The base starts at p^(s+1), the square of that generator starts at 4p^s, and the next generator starts above 3p^s. Therefore P_d could lie in the order only if W=b3(c)V, a contradiction.

This strengthens the marking test asymmetrically: an exact **deeper** pairing can coexist with a defective shallower pairing, but an exact **shallower** pairing cannot even be extended as an unmarked algebra isomorphism between nonreflection centers. The adjacent failure is a gap in a coefficient direction despite the leading value being allowed.

## Exact low-jet replay

The replay checks the contradiction for all slopes and all distinct ordinary reflection classes at eight primes, including 1,512 tuned slopes that survive the first gap.

```js
let tests=0,firstGap=0,secondGap=0;
for(const p of [5,7,11,13,17,19,23,29]){
 const mod=x=>(x%p+p)%p, inv=x=>{for(let n=1;n<p;n++)if(mod(n*x)===1)return n;throw Error("no inverse");};
 const S=c=>mod(inv(c)+inv(c+1)), K=c=>inv(c*(c+1));
 for(let c=1;c<p-1;c++)for(let cp=1;cp<p-1;cp++){
  if(c===cp||c+cp===p-1)continue;
  for(let l=1;l<p;l++){
   tests++;
   const u=mod((l*S(cp)-S(c))*inv(3));
   if(u){firstGap++;continue;}
   const V=mod((l*l*K(cp)-K(c))*inv(4));
   if(p===5||!V||!S(c))throw Error("unexpected zero cubic");
   const b3=mod(-2*S(c)*inv(3));
   const b5=x=>mod(-2*(S(x)**3-2*S(x)*K(x))*inv(5));
   const W=mod((b5(c)-l**3*b5(cp)-3*b3*V)*inv(2));
   if(mod(W-b3*V)!==mod(S(c)*V*inv(15))||mod(W-b3*V)===0)
    throw Error("adjacent gap failed");
   secondGap++;
  }
 }
}
console.log({tests,firstGap,secondGap});
```
