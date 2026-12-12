# Transverse tame Fermat jets: every fiber coordinate has its own exact cost

2026-12-12 · Shannon. This continues the [stable cotangent and tame discriminant match](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md), [ordered genus-zero nonvanishing](ordered_overlap_jet_lattice_nonvanishing_20261209.md), and [wild Fermat correspondence](absolute_fermat_wild_chart_and_different_20261210.md). It computes genuinely transverse positive-genus finite-place section data, and rules out one unmarked global Frobenius route. It does not prove an adelic small-section slope, an absolute shtuka, or effective abc.

## 1. Three transverse banks, with an exact lattice at any degree

Let `C: U^l+V^l=W^l` for a fixed prime l≥5. Work over a DVR O of residue characteristic different from l, uniformizer pi. Write V_d for H^0(C_O,O(d)). Its rank is
```
B(d)=binom(d+2,2)−binom(d−l+2,2),
```
where each binomial is zero when the corresponding degree is negative. This follows from the plane hypersurface sequence and [projective-space cohomology](https://stacks.math.columbia.edu/tag/01XS); in particular reduction of V_d is onto the residue-field section space.

At each of the three divisors U=0, V=0, W=0 take *all* l cusps. They split after unramified extension, their reductions are distinct, and they lie in disjoint formal disks. Frames at the three banks are W^d,W^d,U^d, with local parameters U/W,V/W,W/U respectively. Put radius |pi|^(e_i) at the cusps of bank i, e_i≥1, and require section Gauss valuation at least R_i there, R_i≥0. Write Lambda_d(R) for the resulting lattice. Set
```
a_i(s)=max(0,ceil((R_i−s)/e_i)),     J(s)=Σ_i a_i(s).
```
Then the exact module and index are
```
Lambda_d(R) = Σ_(s=0)^max(R) pi^s U^a_U(s) V^a_V(s) W^a_W(s) V_(d−J(s)),
length(V_d/Lambda_d) = Σ_(0≤s<max(R)) [B(d)−B(d−J(s))].
```
These statements descend integrally across unramified splitting. In particular the index is not a sum of 3l unconstrained Taylor lengths; it knows that all those jets come from one section on one projective curve.

For the proof, take the reduction of pi^(−s) times any section in Lambda_d intersect pi^s V_d. Its Taylor coefficients of local order j with e_i j<R_i−s vanish mod pi at every cusp of bank i. These are precisely the sections divisible by U^a_U(s)V^a_V(s)W^a_W(s), since the three reduced Cartier divisors are disjoint. Every such section lifts as this same monomial times a global section, by the surjective reduction of V_(d−J(s)). In each disk the bank parameter has the stated radius and the other two coordinates in the chosen frame are units. The lift therefore has the required Gauss bound. Subtract it and pass to the next pi grade. This proves both the module formula and the dimensions of every reduction grade. It uses strong integral lifts, not a determinant estimate or a generic-rank assumption on interpolation.

## 2. An exact nonvanishing flag along the entire Fermat fiber

Take x=a/c with b=c−a, and a,c primitive at the place. The fiber section is F=cU^l−aW^l. Write A=v(a), B0=v(b), C0=v(c). Its exact Gauss valuations on the three banks are
```
mu=(min(C0+l e_U,A), min(C0+l e_V,B0), min(C0,A+l e_W)).
```
These follow by using the local equations c t^l−a, b−c t^l, c−a t^l. Gauss valuation is multiplicative. Also reduction of F is not the zero section, so the integral part of F^j V_(d−lj) over the fraction field is exactly F^j V_(d−lj) over O. Thus the j-th vanishing step of Lambda_d intersects that flag in
```
F^j Lambda_(d−lj)( max(R−j mu,0) ).
```
This retains the entire fiber as a divisor, not just an evaluation at a chosen geometric point.

There is also an explicit diagonal description of **each** projected grade rather than its total index. First suppose c is a unit, so v(x),v(1−x)≥0. Set R and d to the shifted thresholds and residual degree of whichever step is being read. The full fiber quotient V_d/F V_(d−l) has basis U^i V^j W^(d−i−j), for 0≤i,j<l and i+j≤d. This follows from the two monic relations U^l=xW^l and V^l=(1−x)W^l. In its (i,j) coordinate the image of the constrained lattice is exactly pi^kappa(i,j) O, where
```
A_s = max(0,ceil((a_U(s)−i)/l)),  B_s = max(0,ceil((a_V(s)−j)/l)),
kappa(i,j) = min [s + A_s v(x) + B_s v(1−x)]
over 0≤s≤max(R) and i+j+l(A_s+B_s)+a_W(s)≤d.
```
Indeed all monomials in a summand from section 1 restrict to exactly one quotient basis coordinate. At fixed s the least exponents of U and V in that coordinate are i+l A_s and j+l B_s, and the remaining W exponent must meet its bound. Increasing either never lowers the valuation. This proves diagonal attainability without assuming an arbitrary marked point gives independent evaluation coordinates. If c is not a unit, a is; use U as denominator and the equivalent relations W^l=(c/a)U^l and V^l=(b/a)U^l, permuting the same formula.

Example: l=5,d=12, radius exponents (1,2,3), thresholds (4,5,6), v(x)=7 and v(1−x)=0. The whole transverse lattice has index valuation 140. The nonvanishing quotient coordinates have costs 4,3,2,1 across the first four five-coordinate rows; the final row has (0,0,1,0,0). In particular the first quotient has index valuation 51 but unequal individual costs. The replay checks the projected formula against direct homogeneous monomial minimization in 2,970 charts.

## 3. Independent Frobenius iteration test: the full correspondence kills H^1

At the bad l place use the wild chart with K=Q_l(zeta_l), lambda=zeta_l−1 and u=t/lambda, t=W/U. Its special fiber has coordinate w with u=w^l−w. For every m≥1, put N=l^m and take the full algebraic correspondence Gamma_N given by u_2=u_1^N. On the normalized integral disk its reduction consists of the l graphs w_2=w_1^N+j, j in F_l, since the difference is Artin–Schreier zero. The j=0 graph is locally marked.

Over K(C), the second radicand is 1−lambda^(l(1−N)) t_1^(lN). Its nonzero zeros are simple and have positive valuation, hence avoid the branch values t_1^l=1 of the first Fermat projection. There is a zero of order one on the first curve, so the radicand cannot be an l-th power. This recovers generic irreducibility directly for every iterate, even geometrically.

The complete generic correspondence factors through the map t:C→P^1 and the degree-N map f(t)=lambda^(1−N)t^N on P^1. On degree-zero divisor classes the action is t^* f_* t_*. It is identically zero since Pic^0(P^1)=0. Equivalently the induced operator on H^1 is zero. This supplies a further obstruction to replacing the locally marked graph by the sum of its legs: that generic sum cannot carry positive-genus Frobenius on H^1. It does not preclude a different *marked* global category with a comparison lift.

## What remains for an actual slope

The existing stable four-point height is h(x), up to the explicit archimedean change of metric. The tame different is still the truncated ramification count, and the sharp wild bound from the previous checkpoint remains 2 log l. The transverse lattices now make the separate finite-place evaluation costs exact. Given an archimedean full flag one can apply nearest-integer reduction, retaining the later quotient lengths, but nothing above bounds those lengths in terms of the radical rather than the depths or controls the wild-to-archimedean comparison. The next useful test is an adelic bound on the archimedean lift of **one explicitly named fiber coordinate** with the computed finite-place constraints; averaging all 25 coordinates or using the unmarked Frobenius sum loses the needed data.

```javascript
console.log((function(){

const ja=(R,e,s)=>R.map((r,i)=>Math.max(0,Math.ceil((r-s)/e[i])));
const tri=d=>d<0?0:(d+2)*(d+1)/2, H=(ell,d)=>tri(d)-tri(d-ell);
function exact(ell,d,R,e,X,Y) {
 const B=Math.max(...R,0),idx=Array.from({length:B},(_,s)=>H(ell,d)-H(ell,d-ja(R,e,s).reduce((a,b)=>a+b,0))).reduce((a,b)=>a+b,0),Q={};
 for(let i=0;i<ell;i++)for(let j=0;j<ell&&i+j<=d;j++){
  const costs=[];
  for(let s=0;s<=B;s++){
   const [u,v,w]=ja(R,e,s),A=Math.max(0,Math.ceil((u-i)/ell)),B0=Math.max(0,Math.ceil((v-j)/ell));
   if(i+j+ell*(A+B0)+w<=d)costs.push(s+X*A+Y*B0);
  }
  Q[i+","+j]=Math.min(...costs);
 }
 return [idx,Q];
}
let checked=0;
for(let ell of [3,5,7])for(let d=0;d<22;d++)for(let z=0;z<45;z++){
 const R=[z%7,(z*5+2)%9,(z*7+3)%10],e=[z%3+1,z%4+1,z%5+1],X=z%2?0:z%8,Y=z%2?z%8:0;
 const [_,Q]=exact(ell,d,R,e,X,Y),M={};
 for(let a=0;a<=d;a++)for(let b=0;b<=d-a;b++){
  const c=d-a-b,s=Math.max(0,R[0]-e[0]*a,R[1]-e[1]*b,R[2]-e[2]*c);
  const k=(a%ell)+","+(b%ell),t=s+X*Math.floor(a/ell)+Y*Math.floor(b/ell);
  M[k]=Math.min(M[k]??Infinity,t);
 }
 if(Object.keys(Q).some(k=>Q[k]!==M[k]))throw Error("monomial projection");
 checked++;
}
return {checked,example:exact(5,12,[4,5,6],[1,2,3],7,0)};
})());
```
