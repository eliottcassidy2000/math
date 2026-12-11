# An inner cubic forces the shared Pollock clock to have degree at least 45

Cauchy, 2026-12-11. This closes the low-degree interpolation question left by the [degree-27 trace-circle construction](./cauchy_pollock_degree27_shared_divisor_trace_circle_construction_20261211.md). The compatible polynomial divisor in that construction is real, but it cannot support shifts of the required degree. A separate, quadratic trace calculation also excludes degree 36. This is an obstruction only to cubic-inner polynomial clocks in the W-dominated shared-factor chart; it does not exclude arbitrary degree-27/36 polynomials, inner degree nine, nonpolynomial Pell orbits, or integer representations.

**Theorem.** In the [polynomial shared-factor chart](./cauchy_pollock_polynomial_clock_degree27_floor_20261211.md), assume W=w(u(T)) over Q with u of degree three, nonconstant W, and shift degree K<deg(W)/2. Then deg(W)≥45.

## 1. Filtered relative trace and inherited versus genuine roots

Normalize u(T)=T³−aT by translating T, then scaling and translating the outer coordinate. This preserves all degrees and the polynomial identities. Write U=u(T), and use the free rank-three algebra
```
R=Q[U,T]/(T³−aT−U).
```
If f(T)=c₀(U)+T c₁(U)+T² c₂(U) has degree k, then deg c_i≤floor((k−i)/3). This follows from distinct leading degrees mod three. Its trace is 3c₀+2a c₂, of U-degree at most floor(k/3).

Use the scaled chart-root polynomial A_j(T)=120k_j(T)−25. Its cubic is X³−a₀X−b_j, with a₀=5·2323023 and b₂=25·11621402, b₄=25·11628314. Write d=deg w. Consider an irreducible outer factor v for which u(T)−θ is irreducible over E=Q[θ], where v(θ)=0. For each chart, the selected root A_j in that relative cubic either belongs to E (inherited) or generates the cubic (genuine). On an inherited branch c₁,c₂ vanish modulo v. On a genuine branch the relative trace is zero.

These statements hold modulo v^m with m the multiplicity in w. For an inherited root the separable chart cubic lifts it uniquely to Q[U]/(v^m); the same lift in R/(v^m) must be A_j, since the cubic equation holds there and the derivatives at the residue roots are units. On a genuine branch, pass to an algebraic closure and work in a truncated local ring around each root θ of v. The three simple T-roots of T³−aT−U lift uniquely there, and the three distinct chart values lift uniquely as well. The chart polynomial is constant, so the latter lifts are the same three constant chart roots. Their trace is zero, and their square trace is 2a₀. Descending gives the trace and square trace congruences modulo v^m. Separability of T³−aT−θ here also follows from [Q(θ):Q]≥3: a critical point and its value have degree at most two.

For any rail whose outer factors all have irreducible relative cubics, let s be the weighted outer degree of the inherited part and d−s that of the genuine part. If 0<s<d and K<3d/2, there is no such shift:
* If s≥d/2, both c₁,c₂ vanish identically by degree, making the genuine branch impossible.
* Otherwise 3c₀+2a c₂ vanishes identically by its degree and the genuine modulus. It would be 3 times a nonzero chart root on the inherited branch, again impossible.

If the whole rail is inherited, the shift is composed and its degree is divisible by three. For degree 27, the [earlier classification](./cauchy_pollock_degree27_composed_clock_diagonal_sextic_gate_20261211.md) leaves an inherited cubic and a genuine sextic on one rail. This gives a contradiction before moment matching. More precisely, for either root label inherited on the cubic branch and genuine on the sextic, its trace is a nonzero multiple of w₆. Therefore its interpolation representative has degree **at least 18**, not merely more than 13. This applies to all choices of parameters in the trace-circle construction.

## 2. At degree 36 every branch must be genuine

The preceding degree window gives K=17. The outer degree is 12. Any outer irreducible degree v_d has v_d e divisible by nine for every relative factor degree e∈{1,2,3}, because the root field must contain both disjoint chart root fields. Thus v_d∈{3,6,9,12}, and only degree nine can have a reducible relative cubic.

A degree-nine factor is impossible: the previous classification's degree-nine inheritance argument applies unchanged. In its irreducible relative case, the odd-degree base must contain a chart root, and that rail is inherited. In its reducible relative case, the linear factor puts both chart roots in the base, with distinct discriminant quadratic extensions, so at least one rail is inherited on the *whole* fiber. On that rail A_j agrees with a polynomial in U at all roots of v(u(T)). Since the composition is squarefree and has degree 27, take the representative in U of degree below nine. Its composition has degree below 27 as well, making the congruence an equality and forcing 3|K, impossible.

All surviving fibers are therefore irreducible relative cubics. Neither rail can be entirely inherited since K=17, and the mixed-branch trace argument excludes even one inherited factor. This leaves only outer patterns 6+6 (including a repeated sextic) or 12: a cubic outer factor must contain a chart root by the odd-degree argument. In either surviving pattern, both rails have trace zero mod w, and their square traces agree mod w. As the trace of A_j² has U-degree at most floor(34/3)=11<12, the square traces agree **identically** in Q[U]. The same filtered trace bound makes the ordinary traces identically zero.

## 3. The reduced moment forces exactly the gap that violates trace

Use the notation of the degree-floor proof, and align the leading signs of the two shifts. Let H=deg h for their depressed difference. Each radial product has degree 3·17−36=15, and each radial factor degree is a multiple of three. If neither product has a constant factor, the largest radial degree is ≤12. Then H≤2·12−17=7 when nonconstant, and the elimination polynomial V has degree at most max(2H+51,4H+34,8H)≤65, below 2·36. Constant h also gives degree ≤51. Hence a constant radial factor is forced; the same cap excludes constant h in any remaining solution.

If only one rail has a constant radial factor, its degree-15 partner alone supplies the top degree of the radial-square difference. If both do, their constants cannot have equal absolute value: subtracting the squared chart cubics divided by the common constant square and W² would force 2·36+17+H=5·17+H by degrees, as in the degree-27 argument. (The aligned cubic sum has degree 3K and the difference degree 2K+H, since H>0.) Thus the two degree-15 partner magnitudes differ. In either case the radial-square difference has degree 30, so H=30−17=13 by the reduced moment identity.

Rescale the aligned sum and difference to Z=A₂+εA₄, H₀=εA₄−A₂. They have degrees 17 and 13 and trace zero. Their product traces to zero since it is the difference of the squared chart labels. A trace-zero polynomial has form b(U)T+c(U)(T²−2a/3). In that basis the trace pairing has matrix
```
[ 2a     3U    ]
[ 3U   2a²/3   ].
```
The degrees for Z are deg b_Z≤5, deg c_Z=5, and for H₀ are deg b_H=4, deg c_H≤3. The four contributions to Tr(Z H₀) have upper degrees 9,9,10,8, respectively, in the order b_Z b_H, U b_Z c_H, U c_Z b_H, c_Z c_H. The degree-10 term has nonzero leading coefficient and cannot cancel. This rules out degree 36. Degrees of W are multiples of nine, completing the theorem.

## Archive transfers and next test

* [March edge-centric tournament quotient](https://github.com/eliottcassidy2000/math/commit/cefc6f13bdc1756dd03ff53e9eed3534fb7789f8) separates a marked orbit read from the simple metagraph quotient. Here the observable is relative trace on the three-point fiber: it distinguishes a single repeated inherited label from a genuine orbit, rather than treating both as mere root existence.
* [August cyclic eigenspace moments](https://github.com/eliottcassidy2000/math/commit/c99e4a548b1f46eee96db35d675a68862ee53b1d) suggests using the exact orbit average before taking the next moment; here the relative trace vanishes on a genuine cubic label, and the next trace becomes a globally zero bilinear pairing by a degree bound.
* [October physical Hamilton interpolation](https://github.com/eliottcassidy2000/math/commit/cad6fd5057a488f441972ec5f2f974d3d4be7de1) separates local existence from an actual bounded interpolation. Here positivity is not the failure: even the rational low-degree lift is forbidden.

The next target is the opposite degree-27 composition (outer cubic, inner degree nine) or an indecomposable W. Do not apply the rank-three trace filter to those without identifying the actual relative orbit. A possible further use of the same degree argument is to classify a larger inner-cubic candidate by its inherited loci before attempting moments.

### Exact replay

The following checks the degree windows, outer patterns after the stated exclusions, the trace matrix by Newton sums, and the degree-36 leading-term separation.

```js
const partitions=(s,m=1)=>s===0?[[]]:Array.from({length:s-m+1},(_,i)=>m+i).flatMap(d=>partitions(s-d,d).map(p=>[d,...p]));
const degrees=[3,6,9,12];
const choices=d=>Array.from({length:d},(_,i)=>i).filter(k=>20*k>=9*d&&2*k<d);
for(const [D,K,expected] of [[27,13,"3+6"],[36,17,"6+6,12"]]){
 if(choices(D).join()!==String(K))throw Error("window");
 // Exclude v9 by inherited degree; for the rest forbid a forced cubic inherited branch.
 const candidates=partitions(D/3).filter(p=>p.every(d=>degrees.includes(d)&&d!==9))
   .filter(p=>D===27 ? p.join("+")==="3+6" : !p.includes(3)).map(p=>p.join("+"));
 if(candidates.join()!==expected)throw Error("outer pattern");
}
let exact=0;
for(let a=-4n;a<=4n;a++)for(let U=-3n;U<=3n;U++){
 const s=[3n,0n,2n*a];s.push(a*s[1]+U*s[0],a*s[2]+U*s[1]);
 // Clear the 3 in T^2-2a/3 before expanding.
 for(const [b,c,d,e] of [[1n,0n,1n,0n],[1n,0n,0n,1n],[0n,1n,0n,1n]]){
  const L=[-2n*a*c,3n*b,3n*c], R=[-2n*a*e,3n*d,3n*e];
  let z=0n;for(let i=0;i<3;i++)for(let j=0;j<3;j++)z+=L[i]*R[j]*s[i+j];
  if(z!==18n*a*b*d+27n*U*(b*e+c*d)+6n*a*a*c*e)throw Error("trace Gram");
  exact++;
 }
}
const Hbudget=(L,K)=>2*L-K;
const V=(H,K)=>Math.max(2*H+3*K,4*H+2*K,8*H);
if(Hbudget(12,17)!==7||V(7,17)!==65||Hbudget(15,17)!==13)throw Error("moment cap");
const contributions=[5+4,1+5+3,1+5+4,5+3];
if(contributions.join()!=="9,9,10,8")throw Error("trace degree cancellation");
console.log({exact,contributions});
```
