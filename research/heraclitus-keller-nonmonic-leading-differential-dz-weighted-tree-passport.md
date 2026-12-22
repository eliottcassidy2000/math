# Nonmonic Keller leading differential as a Davenport–Zannier weighted-tree passport

2026-12-22, Heraclitus. Extends [Erdős's nonmonic Kummer-grade and leading differential gate](https://github.com/eliottcassidy2000/math/blob/362fa4d305c41f6658612e42ee42e859db93a36d/research/erdos-keller-nonmonic-kummer-grade-leading-differential-rational-power.md). The external structural input is F. Pakovich and A. Zvonkin, [Minimum Degree of the Difference of Two Polynomials over Q, and Weighted Plane Trees](https://arxiv.org/abs/1306.4141), in particular their weighted-tree existence theorem (Theorem 3.1 and Section 2.4), and their discussion of algebraic realizations of dessins (Section 2.3). We translate that known theorem into an exact **leading-coefficient multiplicity passport** for the proposed nonmonic Keller obstruction. We do not prove existence of a full Keller mate when the differential test passes.

Let P be polynomial of u-degree r≥2, leading coefficient a(x) nonconstant with s distinct roots and multiplicities m_i>0. A nonzero constant Jacobian mate requires d=gcd(r,m_1,…,m_s)>1 by the Kummer gate, and a polynomial R satisfying
    R'−a' R/(r a)=1,
after rescaling the original leading differential. Every root of a is a simple root of R, and m_i≠r.

## Exact passport criterion when s≥2

Put D=deg a/r. Necessarily D is an integer ≥s and deg R=D. Form signed integers
    nu_i=m_i−r  (1≤i≤s),
    nu_i=−r     (D−s additional entries).
They are all nonzero and sum0. Let N=sum_(nu_i>0) nu_i, and g=gcd_i |nu_i|. Then the differential has a solution for SOME configuration of distinct roots with these multiplicities if and only if
    D−1 ≤ N/g.
This is a multiplicity-only classification: for a fixed a with fixed root positions one must still solve the polynomial differential, or match the actual weighted dessin. The exact associated rational map is F=a/R^r, normalized to take value1 at infinity. Its zero and pole multiplicities are the positive and negative parts of the nu list. All passport realizations belong to finitely many affine classes. Their root configurations are affine-equivalent to algebraic numbers (in particular every ratio of two differences of roots of a is algebraic).

### Proof
First, differentiation of F gives
    F'/F = a'/a−r R'/R = −r/R.
Since R has D simple finite roots and F(∞) is finite and nonzero, normalized F−1 vanishes at infinity to order EXACTLY D−1. Indeed the logarithmic derivative has leading order x^-D with nonzero coefficient, so integrate at infinity; D≥2. Write F=U/V with U,V monic coprime polynomials of degree N. Then
    deg(U−V) = N−D+1.
This is precisely a Davenport–Zannier maximal-cancellation pair for the partitions given by positive and negative nu. Necessity of the gcd inequality is also elementary: F is a g-th power of a normalized rational function of degree N/g, and its order of approach to 1 at infinity remains D−1 when taking a g-th root in characteristic zero. This cannot exceed N/g.

Conversely the weighted-plane-tree theorem of Pakovich–Zvonkin, Section 3, constructs such a pair U,V of precisely the prescribed partitions whenever N/g≥D−1. Its finite zeros and poles give D distinct points, and the logarithmic derivative F'/F has denominator the radical of UV, with D roots. Its decay at infinity is exactly x^-D, hence its numerator is a nonzero constant. Therefore R=−r/(F'/F) is polynomial of degree D with simple roots. Put a=F R^r; since nu_i≥−r, this is a polynomial, with multiplicities exactly m_i and the extra −r poles canceled. The equation R'−a' R/(r a)=1 follows by differentiating. This realizes the leading differential for that passport.

For the geometry, the third branch point is 1, with distinguished preimage infinity of local degree D−1, and all remaining preimages unramified. The weighted plane tree has vertices at the zeros/poles; each edge weight counts parallel edges bounding degree-one faces in the dessin. The tree criterion is the known result that prescribed opposite-shore vertex margins give a connected weighted tree exactly when total divided by their gcd is at least the number of edges. The cited paper proves this by splicing weighted forests, preserving the two margin banks. There are finitely many plane trees of each weighted passport and finitely many choices of marked infinity. The corresponding rational Belyi map has a representative over algebraic numbers. Moving the distinguished preimage of 1 to infinity by an algebraic fractional-linear change leaves only affine moves between representatives with fixed infinity. Thus the ratio (α_i−α_j)/(α_l−α_j) of finite root differences is algebraic for any three distinct roots of a. This algebraicity condition is necessary for an actual constant bracket, not sufficient.

## Consequences and sharpness

1. **Every nonmonic leading coefficient that is a perfect r-th power and has at least two distinct roots is excluded.** Indeed if all m_i multiples of r, none equals r, so all ≥2r. Here D≥2s, N=r(D−s), and g≥r. The criterion forces D−1≤D−s, contradicting s≥2. This is an all-mate-degree obstruction for arbitrary lower coefficients, not merely the rational pure-power chart.
2. **At every PRIME u-degree r, the only remaining possible nonmonic leading coefficients of a Keller pair are scalar multiples of (x−alpha)^(kr) with integer k≥2.** Kummer-grade d>1 forces d=r, and the preceding veto forces one root. The one-root differential alone passes whenever its multiplicity is not r. In particular at u-degree3 all leading coefficients with two or more distinct roots, and all single-root multiplicities other than 6,9,12,…, are excluded. Nonmonic lower coefficients and full mates in these surviving monomial cases are not settled.
3. A genuinely mixed multiplicity example already excluded by the new inequality: r=4,D=4, m=(2,2,6,6). The older Kummer test has d=2 and the degree test passes, but nu=(−2,−2,2,2), N/g=2 <3. No arrangement of the roots can pass the leading differential. This is a multiplicity veto, not a special coordinate computation.
4. The extra test is sharp as a leading-differential condition. For any proper divisor q≥2 of composite r, set
    a=(x^q−1)^(r+r/q),  R=−x(x^q−1).
    Direct differentiation gives R'−a'R/(r a)=1. There are q actual roots and one extra root x=0; the signed passport is q copies of r/q and one −r, a weighted star. Both the Kummer gate (d=r/q>1) and the new criterion pass. This is a literal family of candidate leading coefficients, not a family of Keller pairs. The first example r=4,q=2 is a=(x²−1)^6.
5. For arbitrary complex a with ≥3 distinct roots, a transcendental affine ratio of root differences immediately excludes a nonzero constant bracket. This strengthens the mere count of roots and explains why the surviving multiplicity passports do not give a generic parameter family of actual a's. There are some discrete configurations, not all choices of positions.

## Exact small multiplicity replay

Enumerate integer multiplicity partitions with 2≤r≤12, 2≤D≤7, s≥2, s≤D, none m_i=r, gcd(r,m)>1, at least one m_i>r. These pass the prior elementary multiplicity/Kummer screens (not necessarily the differential). The counts of passing and blocked NEW passport conditions by r are:
```
r    pass   block
2       0       8
3       0       8
4      75      23
5       0       8
6     470      49
7       0       8
8    1310      50
9     395      34
10   3549      73
11      0       8
12   9185     103
```
The integer test is exact, not a numerical solving of root positions:
```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
for(let r=2;r<=12;r++){let passed=0,blocked=0;for(let D=2;D<=7;D++){
 function go(A,rem,lo,G){
  if(rem===0){let s=A.length;if(s<2||G===1||!A.some(m=>m>r))return;
   let nus=A.map(m=>m-r).concat(Array(D-s).fill(-r)),N=nus.filter(n=>n>0).reduce((x,y)=>x+y,0),g=nus.reduce((x,y)=>gcd(x,Math.abs(y)),0);
   if(N/g>=D-1)passed++;else blocked++;return}
  if(A.length===D)return;
  for(let m=lo;m<=rem;m++){if(m===r)continue;let g=gcd(G,m);if(g===1)continue;go([...A,m],rem-m,m,g)}}
 go([],r*D,1,r)}
 console.log(r,passed,blocked)}
```

## Three fresh niche archive mechanisms
* [June signed Tanner/dessin weak-regularity audit](https://github.com/eliottcassidy2000/math/blob/024ad64d70093797feb57980893d3910c0667022/05-knowledge/hypotheses/HYP-2748-lrc14-signed-tanner-dessin-weak-regularity.md): the signs on Delsarte half-arcs matter even if a dessin passport exists. Here the positive and negative root multiplicities are actual two-shore data; an unsigned count would lose the distinction.
* [Integral dessin carry and Petersen divisor Jacobian](https://github.com/eliottcassidy2000/math/blob/5cbed16fe3438b0f3672b3d553e795897f2542e9/05-knowledge/results/mazur_integral_defect_petersen_conic_20261209/README.md): genuine integral lattice/graph correspondence rather than a shared integer. The weighted tree here is an actual realization of a rational logarithmic differential, not an analogy with the odd-cycle Moore map.
* [Reversible batch arities via weighted transportation forests](https://github.com/eliottcassidy2000/math/blob/92d19808f6b332289c33127412b6c530745a7a26/research/bott-reversible-batch-arities-transportation-forest-census.md): cutting an incidence tree forces edge weights from signed margin differences. This is exactly the graph-side reason gcd divides every weight in the known weighted-plane-tree existence theorem, now constraining leading Keller coefficients.

This supplies a complete multiplicity passport classification of one necessary differential gate and a new affine-algebraicity veto. It does not assert that any surviving passport admits a polynomial Q with constant Jacobian, and does not settle the general Jacobian conjecture.
