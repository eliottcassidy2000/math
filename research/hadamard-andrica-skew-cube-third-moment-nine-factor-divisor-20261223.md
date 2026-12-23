# Antisymmetric cubic trades preserve two moments; the prime cube's third defect is a sharp nine-factor register
23 Dec 2026. Extends Euclid's [actual prime-anchored skew cube](https://github.com/eliottcassidy2000/math/commit/1a6455f44aadb6d1858b3dbc8c6878a76e3f157f), Gauss's [two-Latin cofactor Vandermondes](https://github.com/eliottcassidy2000/math/commit/e490b4471757539f2e4e1f7904acad7d7cef8843), and [the cubic circulation carrier](https://github.com/eliottcassidy2000/math/commit/a8bd4382df9656249da5f855453e0987b30fd238).

## Double cover: a general moment transfer
For any cubic undirected graph H with an antisymmetric zero-flow edge assignment x(v,w)=−x(w,v), sum_w x(v,w)=0, form its bipartite double cover. Put factor q+x(v,w) on directed incidence v_left→w_right. At vertex v write A_v=q³+q e2(v), b_v=e3(v), the second and third elementary symmetric polynomials of its 3 signed offsets. Left product N_v^+=A_v+b_v, right product N_v^−=A_v−b_v. Sum of each odd edge power over rows vanishes by antisymmetry. Newton identities in each zero-sum triple give p3=3b,p5=−5e2 b,p7=7e2² b. Hence
    sum_v b_v=sum_v e2(v)b_v=sum_v e2(v)²b_v=0.
Consequently the two shores have equal additive sums and equal sums of squares, for EVERY cubic antisymmetric flow, not only K4. Their third-power difference is exactly
    Δ3=sum (N_v^+)³−sum (N_v^−)³ = 2 sum_v b_v³,
independent of the center q. Thus a new, purely integral shape invariant is the first possible higher defect. Product equality across shores is still exact. For fixed distinct nonzero absolute offsets with admissible common-center prime forms, Dickson conditionally realizes these double-moment trades inside Andrica-width intervals at arbitrarily large centers. No actual Andrica failure is claimed.

## The cube's exact third-moment read
For H=K4 parameterize upper triangular offsets by
    x01=a, x02=b, x03=−a−b,
    x12=c, x13=a−c, x23=b+c.
This is every antisymmetric zero-flow assignment. Vertex third products are
    u0=−ab(a+b),
    u1=−ac(a−c),
    u2=bc(b+c),
    u3=(a+b)(a−c)(b+c).
Their sum is zero. For four numbers summing to zero, sum u^3=−3(u0+u1)(u0+u2)(u1+u2). Expanding the three pair sums yields the exact factorization
    Δ3 = −6 abc (a+b)(a−c)(b+c)
                (a+b−c)(a+b+c)(b−a+c).
The first six factors are the six signed edge offsets (up to sign). Each of the last three vanishes only if two distinct edge magnitudes coincide, for example a+b−c=0 equates c to a+b, b−a+c=0 equates a to b+c, and a+b+c=0 equates a+b to −c. Thus **every actual skew cube with twelve distinct prime factors has nonzero third additive moment defect**, while first and second are exactly zero. Three moments (rather than two) exclude this entire carrier if triple additive balance were a necessary arithmetic condition; no such necessary condition on a true failed Andrica interval is asserted.

### Sharp unit-board divisor
Suppose all twelve entries q±offset are units modulo30. The universal divisor of Δ3 in this whole skew-board class is exactly
    2^14 3^12 5 = 43,535,646,720 = 20*6^12.
More specifically this is the gcd over such integer boards with distinct entries, not an unconditional sharpness assertion for the prime-restricted subclass.

At 2: if q even, all six offsets odd, impossible at a zero-sum triple. Hence q odd and every offset even. Write (a,b,c)=2(a',b',c'); the nine displayed factors each contribute one 2. The minimum additional valuation of their product on arbitrary integer triples is four, as is verified by the mod8 census below (or by parity and the three pair relations). Multiply by6 for one extra 2.

At 3: q cannot vanish modulo3. Otherwise all offsets nonzero mod3, so at each cubic vertex all three incident offsets must have the same residue (only these triples sum to zero). Across each edge antisymmetry then forces opposite vertex signs, impossible on a triangle of K4. Thus q is a unit, forcing every offset zero mod3. Scaling by3 contributes nine powers. The nine reduced factors have at least two zeros modulo3 by the 27-residue census below; multiply by6 for one extra 3.

At 5: imposing the six q±offset pairs to avoid zero, at least one of the nine factors vanishes mod5, by the following full small residue census. Shapes of the census:
```js
function factors(a,b,c){return [a,b,c,a+b,a-c,b+c,a+b-c,a+b+c,b-a+c]}
for(const [p,M] of [[2,8],[3,3],[5,5]]){
 let mn=99;
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++)
 for(let q=0;q<(p===5?5:1);q++){
  let z=factors(a,b,c);
  if(p===5&&z.slice(0,6).some(x=>(q+x)%5===0||(q-x)%5===0))continue;
  let v=z.reduce((s,x)=>s+(x%p===0?1:0)
     +(p===2&&x%4===0?1:0)+(p===2&&x%8===0?1:0),0);
  mn=Math.min(mn,v);
 }
 if(mn!==({2:4,3:2,5:1})[p])throw Error("census");
}
```
All exact. The minima at 2 and3 are attained by reduced (1,1,3) with factors 1,1,3,2,−2,4,−1,5,3, so neither needs additional powers. The same shape scaled by6 at 5 and center q=0 mod5 realizes exactly one factor of5 with all twelve entries units mod5. CRT fixes these residues to the necessary higher precisions, and arbitrary lift adjustments make all six absolute offsets distinct and nonzero. For any putative extra prime ell>=7 choose (a,b,c)≡(1,1,3) mod ell, q≡0 mod ell, so none of the nine factors vanishes; this can be combined with the mod30-unit constraints by CRT. Therefore the stated gcd is sharp for unit boards.

Conditional sharpness for actual prime boards also follows from Dickson. For any fixed extra prime ell>=7 use the same nonvanishing residue pattern at ell. At other primes <=12 not already prescribed, set all offsets zero modulo that prime (q can avoid zero). The prescribed patterns at 2,3,5 allow at least one q residue; at ell the q=0 choice works. All primes >12 cannot be covered by the twelve offsets. After lifting to distinct magnitudes, the tuple q±offset is admissible, so Dickson realizes prime boards for arbitrarily large q, preserving the valuation minima for 2,3,5 and nondivisibility at ell. Their triprime products lie in an Andrica-width interval as before. This is explicitly CONDITIONAL; the actual Euclid board is an unconditional illustration of a nonzero third defect, not of sharp gcd.

For Euclid's board a=14040,b=41232,c=23148 the four vertex b-values are
 −31996810460160,2960081055360,61446740071680,−32410010666880,
and sum of their cubes is 165228544735277232567905222326702571520000 (exact integer replay). Both the shape factorization and the third-moment read are independent of the huge prime center.

The 20*6^12 echo is an arithmetic identity from the nine marked factors and the 2,3,5 residue conditions. It is not a claimed connection to an unrestricted aliquot or elliptic-curve theorem.

Three archive links:
* [Centered lift third moment reads the elliptic trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-lift-moment-elliptic-trace-readout.md): third moments can recover an integral residual missing from all lower reads. Here the exact residual is a nine-factor cube polynomial.
* [Signed Pascal beta windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-window-for-signed-pascal-triangles.md): keeping sign until the appropriate moment separates two canceling contributions.
* [Brier sign-factorized guard bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-one-sided-guard-product.md): a common-sign guard and the two sign shores need not be treated interchangeably; the antisymmetry here dictates exactly which odd powers cancel.

## Concurrent update: actual-prime sharpness is now unconditional
Euclid's three certified prime-anchored skew cubes (https://github.com/eliottcassidy2000/math/commit/6044e20fb6da0776416433c93b7aed7ffca4a9b4) achieve gcd(beta)=14,511,882,240 for beta=e3(R)-e3(C), the coefficient of z in P_C−P_R. Since the first and second raw product moments agree, Newton gives Δ3=3 beta exactly. Thus the already established universal divisor 43,535,646,720 is now also the **unconditional sharp gcd on actual prime-anchored cubes**, by these three certified boards. This sharpness transfer uses their exact finite primality certificates, not Dickson. All anchor intervals are merely containing rough products; no absence of primes is claimed.
