# Quadratic Keller period carrier: prime-power closure and a composite-degree sieve

**PROVED.** For each odd prime power n>=5, the fixed quadratic period carrier H_n has I(H_n)={2}. This includes n=9,27,81 and all higher powers of 3, not covered by the prime-degree resonance. More generally an explicit Kummer digit sieve proves the same for infinitely many composite degrees; for others it forces divisibility of every possible extra grade by named prime powers. This is a fixed-H classification only, not the planar Jacobian conjecture.

Inherit [Heraclitus's normalized carrier and Laurent criterion](https://github.com/eliottcassidy2000/math/blob/a8d0e027a05a29ef1f4e0743d5fd9923c9de8d20/research/heraclitus-keller-quadratic-period-grade-unique-double-degree-window.md) and Hardy's corrected unfactored mod-p resonance in the Fermat/Keller thread. The new ingredient is a *Cartier projection after dividing the actual derivative by p^b*, which excludes grades divisible by p but not by the full named power. It also explains how the p=3 pole degeneracy repairs at higher prime powers.

Let H=H_n=polynomial part of (w²-1)^(n/2), n odd, A=H(1), R=H'/n. Then

    (w²-1)R=wH-A,
    A=(-1)^m binom(2m,m)/4^m, m=(n-1)/2.

The binomial expression follows from the alternating partial binomial sum. H belongs to Z[1/2][w] (expansion of sqrt(1-z) has only dyadic denominators); R is integral at every odd prime by exact division of wH-A by the monic polynomial w²-1. A grade j means H F'-j R F=c nonzero constant, deg F=j. The Laurent criterion gives a unique monic candidate with rational coefficients, so rescale F to be p-integral primitive, c p-integral. Grades divisible by n cannot occur: H^(j/n) is polynomial and its Wronskian is zero. Grade 2 is always present.

Call p^a || n **good** if p∤A and (p>=5 or p=3,a>=2). Kummer/Legendre digit carries give the exact condition p∤A: every base-p digit of m is at most (p-1)/2, since adding m+m then has no carries. In particular each odd prime power >=5 is good. We prove that at a good prime, every admissible j is either exactly 2 or divisible by p^a. Therefore if every prime power of n is good, all j!=2 would be multiples of n, impossible.

## 1. The crucial nontrivial valuation interval 0<b=v_p(j)<a

Write q=p^b, j=q j0. Modulo q the equation is H F'=c. Since H is monic of positive degree, polynomial comparison over Z/p^b shows F' is zero mod q, and c is zero mod q. This implies that the reduction Fbar=G(w^q), since every coefficient whose exponent is not divisible by q is divisible by p; primitive F ensures G!=0.

Also for every coefficient h_i, i h_i=n R_(i-1); hence Hbar=K(w^(p^a)). In particular K is odd, with zero constant term, and Hbar is supported in the zero residue mod q. Divide the original equation by q and reduce mod p:

    Hbar (F'/q)bar - j0 Rbar G(w^q)= c/q mod p.

Now KEEP ONLY the terms of exponent -1 modulo q. In the derivative these are exactly the terms from w^(qk), with coefficient k times the reduced coefficient of F. Thus this projection is w^(q-1)G'(t), t=w^q. In Rbar=(Abar-wHbar)/(1-w²), the matching residue section is exactly

    w^(q-1) [Abar-t K(t^(p^(a-b)))]/(1-t²).

Indeed the A term of the geometric series contributes exponents q-1+2qk; the wH term contributes exponents 2q-1+2qk before its K factor. The constant RHS contributes nothing because q>1. Therefore

    G'(t)/G(t) = j0 [Abar-t K(t^(p^(a-b)))]
                    /[(1-t²) K(t^(p^(a-b)))].

The RHS has a pole of order >=p^(a-b)>1 at zero, since K(0)=0 and Abar is a unit. A rational logarithmic derivative in characteristic p has at most simple poles, even when some residues vanish mod p. Contradiction. This excludes the *entire* intermediate p-adic grade interval, however large j is. It neither assumes F has the quadratic factor nor that the primitive F has unit leading coefficient.

## 2. The unit-grade resonance for p>=5, generalized to a nontrivial K

Suppose p∤j, d=j mod p in {1,...,p-1}. Multiply the original equation by w²-1:

    H[(w²-1)F'-jwF]+jAF=c(w²-1).

Mod p with t=w^p, let B(t)=K(t^(p^(a-1)))=Hbar. On the p-dimensional Fp(t) vector space Fp(w), the operator is d Abar I+B(t)L_d, L_d=(w²-1)∂-dw. Its determinant is nonzero because at t=0 the matrix on 1,w,...,w^(p-1) is the nonzero scalar d Abar I. Thus cbar is a unit by primitivity of F. In the Möbius coordinate u=(w-1)/(w+1), divide by (w+1)^d. The operator diagonalizes on 1,u,...,u^(p-1), with multipliers d Abar+B(t)(2r-d); the RHS becomes cbar 2^(2-d) u(1-u)^(d-2).

For d>=3 choose r=1. Its RHS coefficient is nonzero and its multiplier vanishes where B(t)=d Abar/(d-2). This value is neither +/-Abar nor zero. A root over the algebraic closure exists and is not +/-1 since B(+/-1)=+/-Abar. Polynomial F divided by (w+1)^d has coefficients regular in this basis there: over the localized base at that t, w and u are related by denominators that are units, and the u basis is free. Thus no such F. For d=1 choose r=2; in u/(1-u) its coefficient is 1/(1-u^p), and resonance is B(t)=-Abar/3, again not +/-Abar and nonzero. This leaves d=2.

If j=2+p^v h !=2 with v>=1, put F0=c(w²-1)/(jA), a p-integral polynomial with unit scalar. The unfactored equation for F-F0 has RHS (j-2)H w(w²-1)c/(jA), divisible by p^v. Injectivity of the reduced operator implies iteratively F-F0 divisible by p^v. Its first correction Z=(F-F0)/p^v satisfies modulo p

    (2Abar+B(t)L_2)Z = h [c/(jA)]bar B(t) w(w²-1).

At B(t)=2Abar, divide by (w+1)^2. The zero eigenchannel is r=(p+1)/2, and the RHS there is a nonzero scalar times the coefficient of u^r in u w = u(1+u)/(1-u), namely 2/(1-u^p) for r>=2. Again B(t)=2Abar !=0,+/-Abar; the coefficient cannot have a pole at that location. Contradiction. This proves the unit-grade claim for p>=5, for arbitrary good K, not just K(w)=w.

## 3. Repair the exceptional p=3 chart at a>=2

If p=3 and a>=2, the resonance at t=-1 meets the wrong Möbius denominator. Use v=(w+1)/(w-1) instead, so division by (w-1)^d is regular at w=-1. The diagonal multipliers are d Abar+B(t)(d-2r). For d=1 choose r=0: its multiplier Abar+B(t) vanishes to order at least 3^(a-1) at t=-1, because B is a 3^(a-1)-power polynomial, and Abar+B(-1)=0. The RHS is a nonzero scalar times v/(1-v); its residue-zero coefficient is v^3/(1-v^3), with v^3=(t+1)/(t-1), so it vanishes to order exactly one. The inverse has a genuine pole, contradiction. Coefficients must be regular: valuations of the three basis components at w=-1 are 3 times the coefficient valuation plus r, and cannot cancel across r.

For d=2 and j!=2, use the same correction Z as above with v chart. The r=0 multiplier is 2(Abar+B(t)), with the same higher-order zero. The right side is a nonzero scalar times B(t)vw. Since w=-(1+v)/(1-v), the residue-zero coefficient is -2 v^3/(1-v^3), again of exact order one (and B(-1)=-Abar is nonzero). Contradiction. The one-place pole multiplicity that fails for n=3 repairs as soon as n contains 3². No assertion is made for p=3,a=1.

## 4. Consequences and finite check
For odd n>=5 the product of good p^a divides any extra grade (j!=2). If all prime factors are good, I(H_n)={2}. In particular every odd prime power n>=5 is closed. Through n=501 this certifies 126 odd degrees, including 33 composites:
9, 25, 27, 49, 55, 65, 81, 115, 119, 121, 125, 133, 169, 171, 203, 217, 243, 253, 265, 275, 289, 301, 305, 319, 329, 341, 343, 355, 361, 365, 377, 403, 481.
For partial examples n=15 forces 5|j for every extra grade; n=63 forces 9|j; n=105 forces 35|j. A surviving grade is not a witness. The criterion does not settle all composites.

At these fully closed degrees, the [arbitrary-amplitude Kummer grade image](https://github.com/eliottcassidy2000/math/blob/830bcf001427e7bde80370743ff5a13312b6ed8e/research/nemenyi-keller-arbitrary-amplitude-kummer-grade-image-nonpure-binomial.md) for P=A(x)H(C(x)y+D(x)) is zero unless A=E^n up to constant, in which case it is the one-dimensional space spanned by C A' E² (for nonconstant A). It is not an unrestricted Jacobian classification.

Three fresh archive mechanisms:
- [Ramanujan signature-four central-binomial quarter series, THM-3012](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/01-canon/theorems/THM-3012-central-binomial-quarter-series-and-the-spherical-euclidean-wall.md) supplies the exact half-integer binomial normalization; the new test retains p-digit content rather than real asymptotics.
- [September quadratic logarithmic scout](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/continuing15_20260909_quadratic_logarithmic_scout.md) supplies the simple-pole obstruction, now on a finite-characteristic Cartier section instead of the generic elliptic level.
- [Gilbreath shift Cartier borrow budget](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/lagrange_gilbreath_shift_cartier_borrow_budget_20261212.md) gives the prime-power fixed-stride viewpoint and the need to divide the correct integral quantity before projecting. The new derivative section selects exponent -1, not exponent 0.

## 5. Replay of the carrier and projection identities
The following exact calculation uses odd degrees through 501. It checks 65540 coefficient support identities and 1116 exact residue section coefficients for intermediate b, and lists the 126 fully certified degrees. It is not an exhaustive grade search; the proof is all-depth.
```js
let gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a};
function frac(a,b){let g=gcd(a,b);return [a/g,b/g]}
function mod(x,p){return Number((x%BigInt(p)+BigInt(p))%BigInt(p))}
function inv(x,p){for(let i=1;i<p;i++)if(x*i%p===1)return i;throw Error("nonunit")}
function red(f,p){return mod(f[0],p)*inv(mod(f[1],p),p)%p}
let good=[],closed=[],partial=[],checks=0,project=0;
for(let n=5;n<=501;n+=2){
 let H=Array.from({length:n+1},()=>[0n,1n]);let f=[1n,1n];H[n]=f;
 for(let k=1;k<=(n-1)/2;k++){f=frac(-f[0]*BigInt(n-2*k+2),f[1]*BigInt(2*k));H[n-2*k]=f}
 let R=H.slice(1).map((f,i)=>frac(f[0]*BigInt(i+1),f[1]*BigInt(n)));
 let rem=n,fac=[];for(let p=3;p<=rem;p+=2){let a=0;while(rem%p===0){rem/=p;a++}if(a)fac.push([p,a])}
 let g=[];for(let [p,a] of fac){
  let h=H.map(f=>red(f,p)),r=R.map(f=>red(f,p)),A=red(R[0],p);
  if(!A||p===3&&a===1)continue;
  g.push(p**a);let q=p**a;for(let i=0;i<=n;i++){if(i%q!==0&&h[i])throw Error("not power");checks++}
  for(let b=1;b<a;b++){let Q=p**b;
   for(let k=0;k<=Math.floor((n-1-(Q-1))/Q)+2;k++){
    let lhs=(r[Q*(k+1)-1]??0)-(k>=2?(r[Q*(k-1)-1]??0):0),rhs=(k===0?A:0)-(k>=1?h[Q*(k-1)]:0);
    if((lhs-rhs)%p!==0)throw Error("project");project++;
   }
  }good.push([n,p,a]);
 }if(g.reduce((x,y)=>x*y,1)===n)closed.push(n);else if(g.length)partial.push([n,g]);
}
console.log({good:good.length,closed,partial:partial.slice(0,25),checks,project});
```
