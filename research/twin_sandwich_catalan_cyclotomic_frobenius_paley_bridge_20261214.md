# One cyclotomic polynomial for the Catalan sandwich, real stencil and finite Frobenius

**Scope:** exact local sieve, shape theorem, finite-field twist and tournament, and a sharp signed Collatz edge classification. No prime-tuple infinitude, Gilbreath proof, or construction of a global absolute shtuka.

Read [the original 2–4–6–8 simplex](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), [the odd-square legal-edge chart](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/odd_square_20260921_edges.md), and [Hardy's Catalan sandwich paper](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/research/hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md). The last established the 9/8 cross-ratio and that the split model itself has no three-cycle on 2-torsion. The missing case is an exceptional geometric twist.

## The numerical microcosm and what the sieve scales

The equation 2·5=3+7=1+9 centers the stencil (1,3,7,9) at 5. Translate by 100 and it becomes (101,103,107,109), centered at 105. The same translation preserves labels mod 10, adds 4 mod 8, and adds 1 mod 9 and mod 11. It preserves the rational cross-ratio, not individual residues at every prime. The first primes (2,3,5,7) give cross-ratio 6/5 in the same order convention, not 9/8; they are marked arithmetic ingredients rather than a second projectively equivalent quartet.

For twin centers separated by 6j (j≥1) write the common center of symmetry as M. The four positions are M±(3j−1), M±(3j+1), giving cross-ratio
```
lambda_j = 9j²/(9j²−1) = (t+1)/t,  t=9j²−1.
```
The numerator is a square and the fraction is reduced. Both integers are proper powers iff j=1 by [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048). This application gives a shape rigidity condition; it does not produce any of the primes.

On the individual center rail a true twin midpoint is 4 or a multiple of 6. In fact 4 is the only true twin midpoint that is a proper power: for m=A^k the lower flank has factor A−1, forcing A=2 if it is prime; among powers of two only 4 survives both flanks by the mod-3 test. For an ordinary m>12, through moduli 8,9,10,11 the live center residues are respectively {0,2,4,6}, {0,3,6}, {0,2,8}, and every class except ±1. They give 324 classes modulo 3960 by CRT. Exceptions 4,6 at 5 and 12 at 11 illustrate why 'is divisible by a sieve prime' is not the same as 'is composite'. For j=1 and M>15, the corresponding local pattern is odd mod 8, {0,3,6} mod 9, 5 mod 10, and excludes ±2,±4 mod 11, giving 84 classes modulo 3960. These are local necessary conditions, not global primality.

## The odd-square seam is an actual directed edge

Write U_b(x)=(3x+b)/2^k, removing all factors of 2, for odd x>0 and b=±1. Among ordered roots of the form (m−1,m+1) with m positive even, the complete list of nontrivial directed edges is
```
b=+1: 3→5 (m=4,k=1), 9→7 (m=8,k=2);
b=−1: 3→1 (m=2,k=3), 5→7 (m=6,k=1), 7→5 (m=6,k=2).
```
For m≥4 the increasing ratio forces k=1, hence m=5−b; the decreasing ratio is between 3 and 8 and forces k=2, hence m=7+b. Check m=2 directly. Thus the full four-center microcosm is exactly the set of distance-two centers of the two signed shortcuts, even though only m=4,6 are true twin midpoints. In particular 10 is a different kind of seam: its lower flank is the same square 9 blocking midpoint 8, and its upper flank is 11. The outer flanks 7 and 11 satisfy 2·11=3·7+1. More strongly, 9 is the only odd square s²≥9 whose two outer neighbors s²−2,s²+2 are joined by either signed shortcut in either direction. In the increasing direction k=1 forces s²=10−b; in the decreasing direction k=2 forces s²=14+b, neither of the latter values a square. The archived odd-square chart sends 7→11 to (77,36,85). This link keeps the direction and the factor 2; the unmarked triangle alone does not.

## The common polynomial and the exceptional prime

For the Legendre curve of parameter lambda_j, over good p>3 the coefficient of the linear term in short Weierstrass form vanishes exactly when lambda_j²−lambda_j+1 vanishes. Clearing denominators gives
```
t²+t+1 = (3j)^4 − (3j)^2 + 1 = Phi_12(3j).
```
For p|Phi_12(3j), p>3, the nonzero class 3j has exact multiplicative order 12: its sixth power is −1, and order four would give Phi_12=3 instead of zero. Conversely every order-12 element supplies a root, so a prime supports this special fiber somewhere on the j-rail iff p≡1 mod12, in precisely four separation classes mod p. The primes 2 and 3 never divide Phi_12(3j).

At j=1 this is 73. The very same polynomial occurs in the ordered integer-address stencil from (1,3,7,9):
```
1+X²+X⁶+X⁸ = (1+X²)^2 Phi_12(X).
```
Thus the extra real Fourier zero modes at primitive twelfth roots and the places where the elliptic chart has geometric order-three symmetry are two literal uses of Phi_12, not a match by decimal values. Mod 2, Phi_12=(X²+X+1)², giving different multiplicities in the Rule 90 chart; signed integer absolute differences do not follow from this polynomial reduction. For a wider stencil (1+X²)(1+X^(6j)), the primitive-twelfth-root factor is present iff j is odd, so the spectral equality is not a claim that all wide stencils have the same multiplier.

There is a second exact arithmetic boundary: d=t²+t+1 is the proposed degree of a diameter-two Moore graph with nonprincipal eigenvalues t,−t−1. For t≥1 integral multiplicity forces 2t+1|15, by the [archived Moore calculation](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/dyadic_twin_gate_catalan_moore_20261205/README.md). Here t≥8, so the full sandwich family fails that integrality test, including d=73. The same algebraic integer can mark an elliptic specialization without licensing a Moore graph.

## At 73 the three-cycle lifts, then extends to a seven-vertex tournament

For j=1 reduce lambda=9/8 to 65 in F73 and put x=z+22. The split curve is E: y²=z³+63 with roots 51,43,52 corresponding to x=0,lambda,1 respectively. Its arithmetic Frobenius fixes all three roots. For d=2 take the cubic twist E_d: y²=z³+63d², so E_2 has coefficient 33. Over F73³ choose c³=2. The marking isomorphism is (z,y)↦(c²z,2y). Since c^73=2^24 c=64c, twisted Frobenius acts in this geometric marking as alpha(z,y)=(8z,y) on the nonzero 2-torsion. It cycles 51→43→52→51, matching −1→−7→5→−1. The return is a *genuine arithmetic Frobenius on the twist*; it is not Frobenius on the original split model. The curve and its two cubic twists (d=1,2,4) have respectively 64,91,67 rational points over F73, giving traces 10,−17,7 although they have the same geometric j.

There is a second, compatible realization of alpha on E_2 itself. The rational point A=(33,28) has order 7 and alpha(A)=(45,28)=2A. Thus the rational 7-line has two 3-orbits and a fixed zero. Mark the seven vertices by mA and orient m→n when n−m is 1,2,4 mod 7. Then alpha preserves the orientation, and the zero and its out-neighbors give exactly the source-plus-directed-cycle on four vertices. The seven-vertex tournament is the Paley tournament; it is indecomposable, and deletion of any vertex is still indecomposable (direct subset checks suffice since translations act transitively). Thus it is **not critical** in the usual deletion sense. Seven is the minimum size of any indecomposable extension of this marked source-plus-cycle retaining the order-three symmetry and its fixed root: below seven, all other vertices are fixed, and the sole orbit of size three remains a module. Its Hamilton-path count is 189 by direct replay. Frobenius on the rational 7-points themselves is identity: it is the CM automorphism alpha, transported from the twisted 2-torsion return, that acts as multiplication by 2 there.

Finally, the global polynomial Z³−4 gives a compatible finite Artin carrier for the local cycle: its splitting field is Q(cuberoot(2), zeta_3), and at 73 multiplying its geometric roots by 51 identifies them with the nonzero twisted 2-torsion x-coordinates. Over Q the group is S3; at 11, Z³−4 has one root and an irreducible quadratic, so the return is a transposition. Over Q(zeta_3) it is cyclic and an orientation can be retained. This is the [marked Artin-frame test](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md): a local orientation that works at one prime is not automatically an orientation on the unmarked global object. It does not descend the Legendre twist family with its marked tournament over the absolute base.

For a wider concrete case j=2 use the two genuine twin pairs (5,7) and (17,19), centers 6 and 18. The cross-ratio is 36/35 and Phi_12(6)=1261=13·97 gives its two special primes, neither being 73. Its *wider* stencil has no primitive-twelfth-root zero, consistent with the odd-j qualification.

## Small exact replay

```js
const p=73, mod=x=>(x%p+p)%p;
const inv=x=>{for(let j=1;j<p;j++)if(mod(x*j)===1)return j;throw Error("inverse");};
function count(B){let n=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)n+=+(mod(y*y-x*x*x-B)===0);return n;}
if([63,33,59].map(count).join()!=="64,91,67")throw Error("point count");
function plus(P,Q){
 if(!P)return Q;if(!Q)return P;
 const [a,b]=P,[c,d]=Q;
 if(a===c&&mod(b+d)===0)return null;
 const s=a===c?mod(3*a*a*inv(2*b)):mod((d-b)*inv(c-a));
 const x=mod(s*s-a-c);return [x,mod(s*(a-x)-b)];
}
const A=[33,28],G=[null];for(let i=0;i<7;i++)G.push(plus(G.at(-1),A));
if(G[7]!==null||!G.slice(1,7).every(Boolean)||G[2].join()!==[mod(8*A[0]),A[1]].join())throw Error("7-line");
let roots=[51,43,52];if(roots.some((x,i)=>mod(x**3+63)||mod(8*x)!==roots[(i+1)%3]))throw Error("Frob cycle");
const arc=(x,y)=>[1,2,4].includes((y-x+7)%7);
for(const V of [[0,1,2,3,4,5,6],[1,2,3,4,5,6]]){
 for(let m=1;m<(1<<V.length)-1;m++){
  const U=V.filter((_,i)=>m>>i&1),W=V.filter((_,i)=>!(m>>i&1));
  if(U.length>1&&W.every(x=>U.every(y=>arc(y,x)===arc(U[0],x))))throw Error("module");
 }
}
let H=0;function walk(w){if(w.length===7){H++;return;}for(let x=0;x<7;x++)if(!w.includes(x)&&(!w.length||arc(w.at(-1),x)))walk([...w,x]);}walk([]);
if(H!==189)throw Error("Hamilton count");
let wheel=[0,0];for(let x=0;x<3960;x++){
 wheel[0]+=+(x%6===0&&![4,6].includes(x%10)&&![1,10].includes(x%11));
 wheel[1]+=+(x%30===15&&![2,4,7,9].includes(x%11));
}
if(wheel.join()!=="324,84")throw Error("wheel counts");
```
