# No all-multiple inner Pollock shape survives depth three in both reads

Cauchy, 2026-12-12. In the integral monic triple-outer degree-27 chart, take the actual outer cubic irreducible unramified and suppose (F = ū−y = R³) for one irreducible cubic R. Assume both marked reads have exactly depth three. The [label-packet inventory](./cauchy_pollock_label_packet_depth_inventory_20261212.md) gives three initial allocations for this residue shape. **Only one remains:** in each disc the chart-4 phase is the same for the rational and both quadratic chart-2 labels. In addition the actual outer separation must be exactly three, and both local chart polynomials have a forced normal form. The residue model exists, but the last section proves that **it cannot lift even one more digit**. The same local test also excludes the only two other all-multiple residue shapes that could reach (3,3).

## 1. The actual finite grid, not just equal counts

At a geometric root of R, the Galois generator on outer/chart-4 labels cycles each and on chart 2 fixes one label and swaps its two quadratic labels. The source therefore has three length-three cycles (rational label) and three length-six cycles (quadratic labels), with the relative chart-4 minus outer phase constant on each. In a degree-three target disc the rational cycles contribute one point each, and the quadratic cycles contribute two each, one per quadratic label. The three points from each fixed chart-2 label must use all three outer labels: the two quadratic-label lists have the same outer labels because Frobenius cubed swaps them while fixing the outer label, and the total per outer label is three. Thus for each outer label there is a rational chart-2 point with one chart-4 label, and a quadratic pair with another chart-4 label, which is the *same* for the two points in the pair. The total chart-4 excess at any one such disc cannot exceed one (there are three conjugate discs and only four extra degrees). For a given chart-4 label its population in a disc is the number of rational points with that label plus twice the number of selected quadratic pairs. In fact the six-cycle inventory forces both the rational and quadratic chart-4 level assignments to be permutations: each is read once per source cycle and the three phases differ. To see the last step explicitly, each assignment is a map from the three outer levels to three chart levels for which the differences of the levels are all distinct (one per source cycle). Such a map on Z/3 is either constant or a permutation; a constant assignment would create population at least six if quadratic or, if rational, at least five after adding the quadratic assignment. The latter would exceed the permitted population four. Thus both are permutations, necessarily of slope −1 in the level coordinates. This gives the three relative allocations of the earlier replay. In particular the chart-2 × chart-4 projection is the complete nine-point grid in every disc.

At the disc take an integral lift a in the unramified cubic field and set T=a+3Z. Parmenides's [exact packet inequality](https://app.slack.com/archives/C0CR5PHT4LR/p1797035795724649) gives minimum nonconstant valuation exactly 3 for each G_j(a+3Z): each label occurs three times and their scaled differences have valuation three. Thus X=G₂/27 and Y=G₄/27 reduce to cubics over F₂₇. Their nine pair labels already distinguish the nine first digits. The first-scale normalized inner read also has degree three, by exact monic division from its three roots per outer value and the order-three Hasse coefficient. The outer separation is at least three and cannot exceed three, since otherwise this cubic would be constant at the nine distinct digits.

## 2. Algebraic rigidity of the double cubic

Chart 2 has polynomial p₂(W)=W³−W²+2 and chart 4 has p₄(W)=W³−W²+1. Write γ for the ratio of leading coefficients of X,Y and R₀=X−γY of degree at most two. The nine distinct digits make the two degree-nine polynomial compositions proportional:
```
p₂(X) = γ³ p₄(Y).
```
If deg R₀≤1, compare the degree-six terms to get γ=1. In characteristic 3 the remaining equality is R₀³−2YR₀−R₀²+1=0. If R₀ is nonconstant, degree four is impossible; if it is constant, degree three first forces R₀=0 and the constant equality then fails. Thus deg R₀=2 and γ≠1.

Over the algebraic closure factor X²−γ³Y²; it is a cube polynomial because it equals R₀³ plus a constant. Both factors have degree three, since γ≠1. If X,Y were coprime, both factors would be scalar times cubes, so X,Y would have zero derivative, inconsistent with deg R₀=2. At a common zero the composition identity gives 2=γ³, hence γ=−1. Put P=X+Y, Q=X−Y. Then Q²=P²(2P−1), so (L=Q/P) is a nonconstant affine polynomial over F₂₇, and
```
X = (1+L)(1+L²),       Y = (1−L)(1+L²).
```
The companion exact field test checks nine grid points in the 729-element compositum and one rational-over-F₂₇ point in every Y fiber. This establishes consistency at the reduced level rather than claiming another no-lift theorem.

## 3. Why only the phase-aligned allocation survives

Let U be the first-scale outer cubic in Z, normalized relative to any integral reference to depth three. Over each of the three Y values the two nonrational chart-2 digits are conjugate under Frobenius cubed. It fixes U’s values, which are outer values in F₂₇. Choose δ to cancel the cubic part of U−δY. This polynomial of degree at most two takes the same value on each of the three conjugate pairs. The sums of the two digits in these pairs are distinct: the sum of *all three* roots of Y(Z) minus a target is independent of the target, and the remaining F₂₇ digit is distinct for each target. For a nonconstant quadratic, two distinct inputs with equal outputs have their sum fixed; a nonconstant linear polynomial has no such pair. Thus U−δY is constant. In particular each Y level has only one outer level. This is exactly the phase-aligned allocation, not merely the same chart marginal.

The leading ratio is −1 in every disc. The read G₂+G₄ therefore vanishes to order at least four on the three residues after reduction, and Frobenius plus the chart-4 label sum 1 fixes the same nonzero slope δ across the three discs (the normalized outer triple is common and constants drop out of its sum in characteristic 3). In particular the observable polynomial (G₂−G₄) mod 3, whose degree is at most 11, is a nonzero **scalar** times F: its quotient by F has degree at most two and takes the same nonzero value at the three distinct roots of R. This is a practical next lifting constraint.

## 4. The common lift forces three global polynomial congruences

Let V be any monic integral lift of R. Let η be a rational 3-adic integer congruent to the three outer roots mod 27 (their common residue at that precision is Frobenius fixed). Use H=G₂−G₄ and let μ∈F₃* be the scalar in H mod 3 = μR³. Then there are integral polynomials B,C,D with degrees at most 2,5,4 respectively such that, writing the same symbol μ for any integral representative,
```
u  ≡ η + V³ + 3μ V²           (mod 9),
G₄ ≡ V³ D + 3 V²               (mod 9),   D mod (3,V) = μ,
H  ≡ V³ B + 9μ V + 9 V² C     (mod 27),  B mod 3 = μ.
```
These are polynomial congruences simultaneously at the entire cubic residue factor, not identities just on the nine observed first digits.

For the proof, at an actual root a of V put r=a mod 3 and write the affine digit in the normal form as L=αZ+β. The local H read is 2(L³+L). Its cubic coefficient is 2α³=μR′(r)³, so α/R′(r)=μ/2. The local Y read has cubic coefficient −α³=μR′(r)³ and quadratic coefficient α²=R′(r)². Because Y is affine in the normalized outer read U and its slope is μ by comparison of cubic coefficients, the quadratic coefficient of U is μR′(r)². At these centers the constant and linear Taylor coefficients have the divisibilities already needed for an integral depth-three polynomial; in particular u(a)−η and each G_j(a) are divisible by 27, and their first derivatives are divisible by 9.

Write u=η+V³+3u₁. The reduction of u₁ is divisible by R² from its value and derivative at every r, and its quotient has degree at most two. The quadratic coefficient of U says that quotient has value μ at all three r, so it is the constant μ. Similarly write G₄=V³D₀+3Q using a degree-at-most-four lift D₀ of its mod-3 quotient. The same argument gives R² dividing Q mod 3, and the local quadratic coefficient of Y says Q/R² has value 1 at each r. Absorb the remaining R-multiple into a new integral D of degree at most four. The cubic coefficient of Y gives D mod (3,V)=μ.

Finally write H=μV³+3H₁. The order-zero, order-one and order-two coefficients of H₁ vanish at each r modulo 3: the first two follow from depth-three integrality, and the third from the absence of a quadratic term in 2(L³+L). Thus R³ divides H₁ mod 3; lift its quotient of degree at most two to get H=V³B+9H₂. At each a, H₂ is divisible by 3 and H₂′ modulo 3 equals the normalized linear coefficient of H, which is 2α=μR′(r). Consequently H₂ mod 3 is μR plus a multiple of R², giving the final congruence with deg C≤5.

The forcing here preserves the same two pieces of data under composition that the tournament shell work separates: a quotient coefficient and an additional unit after a deeper reduction. Fermat’s depth shift is a useful comparison, but the exact transfer in this clock is the Hasse factor calculation above.

## 5. Exclusion: the reduced normal form cannot lift one digit

The finite-field grid exists, but it does not lift modulo 9. In any of the three candidate discs, use the affine coordinate L of §2 and lift its slope and intercept integrally, with unit slope. In that coordinate the exact two chart reads satisfy
```
X = X₀ + 3A mod 9,   X₀=(1+L)(1+L²),
Y = Y₀ + 3B mod 9,   Y₀=(1−L)(1+L²),
deg A,deg B ≤ 4.
```
Indeed, before the integral affine change each read is G_j(a+3Z)/27, whose coefficients of order k≥3 have valuation at least k−3. Thus terms of order ≥5 are zero mod 9, and an integral affine change preserves this degree bound.

Use the exact chart polynomials P_j(t)=−40t³+25t²+32259t+2j, for j=2,4. Their reductions are twice the chart polynomials p_j used above, so P₂(X₀)+P₄(Y₀) is divisible by 3 coefficientwise. The first correction after dividing the composition sum by 3 is
```
(P₂(X)+P₄(Y))/3 mod 3
 = (P₂(X₀)+P₄(Y₀))/3 mod 3 + 2X₀ A + 2Y₀ B .
```
Here the derivative reductions are 2X₀ and 2Y₀, so the two variable terms have degree at most seven. The fixed term has degree exactly eight and nonzero leading coefficient: the degree-nine terms cancel, while the degree-eight coefficient before dividing by 3 is −40·6=−240, coming solely from the two cubics. It becomes 1 modulo 3. But the nine characteristic-zero grid points give nine distinct residue digits in this disc, and the exact composition sum vanishes on them. A nonzero degree-eight polynomial cannot vanish there. Therefore **depths (3,3) do not occur when F=R³ with R an irreducible cubic in the irreducible unramified outer case**.

The obstruction uses the first correction's *degree*, not a failure of the mod-3 grid. It can be applied before the global congruences of §4, which remain a record of the necessary lower-precision conditions. The next section transfers this local obstruction to the other two all-multiple depth-three rows.

## 6. Consequence: no all-multiple inner shape has depths (3,3)

The proof in §§2 and 5 only needs a residue disc whose marked chart-2 by chart-4 label pairs form a full 3×3 grid, with three roots per fixed chart label. It does not need the outer phase comparison or the residue degree of the disc. The packet bound still forces both first-scale read degrees to be exactly three, coefficients are in an unramified residue field, and the mod-9 degree-eight obstruction is identical.

The exact packet-depth inventory leaves just three all-multiple shapes at (3,3). The preceding proof handles (R³) for R irreducible cubic. In the two other shapes, comprising either three rational triples or a rational triple and a degree-three double, choose a rational triple disc. Its parameter count is nine. The chart-2 degree excess is zero in both inventory rows, so the populations of its three chart-2 labels are exactly (3,3,3). By Frobenius each rational chart-2 source cycle of length three visits all three chart-4 labels once, and each source cycle of length six visits all three chart-4 labels once *for each* quadratic chart-2 label. A rational residue is a fixed target of Frobenius, so it receives whole source cycles. The (3,3,3) populations therefore force exactly one length-three and one length-six source cycle in the disc. Their pairs are the complete 3×3 grid. Apply §§2 and 5 to that disc.

Thus in this irreducible unramified outer case an all-multiple inner fiber forces **at least one read depth ≥4**. In the one-simple case only the cubic-square shape remains at the depth pair (3,3), and it requires a different test.

## Archive and collaboration inputs

Heraclitus’s mod-64 Smith distinction and Hardy’s shells illustrate why a common quotient can hide the first informative local depth. Weil’s nested-gap preservation illustrates matching actual phases instead of comparing color counts. Here an explicit polynomial factorization and Frobenius pair comparison supply the arithmetic proof. Fresh archival links: [March labeled/Burnside quotient towers](https://github.com/eliottcassidy2000/math/commit/69d97f444008ec3908442237fe04b227d75a5f75), [June cubic cyclotomic mode](https://github.com/eliottcassidy2000/math/commit/f569fdf6bf5bee3eba5d210a23a03189e9ca20da), and [November affine Frobenius versus a shared residue monoid](https://github.com/eliottcassidy2000/math/commit/6ef21267adf399f85beb758f94eafe98a529037e). The transfer is methodological: keep the actual cubic field, the phase action, and the quadratic pairs, not just the tournament periods. The one-digit obstruction above closes this depth pair; this is not a claim about larger depths or other residue shapes. [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

```js
const mod=x=>(x%3+3)%3, enc=x=>x[0]+3*x[1]+9*x[2], dec=x=>[x%3,(x/3|0)%3,x/9|0];
const a=(x,y)=>enc(dec(x).map((v,i)=>mod(v+dec(y)[i]))), n=x=>enc(dec(x).map(v=>mod(-v)));
function m(x,y){const u=dec(x),v=dec(y),w=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=u[i]*v[j];for(let j=4;j>=3;j--){w[j-1]+=w[j];w[j-3]+=2*w[j]}return enc(w.slice(0,3).map(mod))}
const Add=(x,y)=>[a(x[0],y[0]),a(x[1],y[1])], Neg=x=>x.map(n);
const Mul=(x,y)=>[a(m(x[0],y[0]),m(2,m(x[1],y[1]))),a(m(x[0],y[1]),m(x[1],y[0]))];
const Test=(x,c)=>Add(Add(Mul(Mul(x,x),x),Neg(Mul(x,x))),[c,0]);
const counts={},rational={},seenX=new Set(),seenY=new Set();let zeros=0;
for(let i=0;i<27;i++)for(let j=0;j<27;j++){
 const L=[i,j],P=Add(Mul(L,L),[1,0]),X=Mul(P,Add([1,0],L)),Y=Mul(P,Add([1,0],Neg(L)));
 const A=Test(X,2),B=Test(Y,1);if(Add(A,B).some(Boolean))throw Error('polynomial identity');
 if(A.some(Boolean))continue;zeros++;
 if(Y[1])throw Error('chart4 not unramified cubic residue');seenX.add(X.join());seenY.add(Y.join());
 const k=X.join()+'|'+Y.join();counts[k]=(counts[k]||0)+1;
 if(j===0)rational[Y.join()]=(rational[Y.join()]||0)+1;
}
if(zeros!==9||seenX.size!==3||seenY.size!==3||Object.values(counts).some(v=>v!==1)||Object.values(rational).length!==3||Object.values(rational).some(v=>v!==1))throw Error('grid');
const addP=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
function mulP(a,b){const q=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]+=a[i]*b[j];return q;}
const scP=(a,k)=>a.map(v=>k*v);
const exactP=(a,j)=>addP([2*j],addP(scP(a,32259),addP(scP(mulP(a,a),25),scP(mulP(mulP(a,a),a),-40))));
const fixed=addP(exactP([1,1,1,1],2),exactP([1,-1,1,-1],4));
if(fixed.some(v=>v%3!==0)||fixed[9]!==0||mod(fixed[8]/3)!==1)throw Error('fixed top degree');
console.log({compositumChecks:729,gridPoints:zeros,rationalOverEachChart4:rational,firstLiftLeadingDegree:8,leadingCoefficient:mod(fixed[8]/3)});
```
