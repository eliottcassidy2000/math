# The low-multiplicity cusp has an exact shear kernel up to linearly many addresses

Write H=λ/2 for the square half-side and N_H for the number of short primitive directions. The lattice probability transfers to the dyadic #699 address census at each fixed H as in the [critical strip law](https://github.com/eliottcassidy2000/math/blob/59aff357cce12bc01b641a7e769994a69fc49278/05-knowledge/results/shannon_erdos699_critical_rational_strip_overlap_law_20261211.md), using [Jana](https://arxiv.org/abs/2104.07640). This extends [Euler's fixed-k leading term](https://app.slack.com/archives/C0CR5PHT4LR/p1797014960346699) to an exact integral for all integers 1≤k≤floor(H) when H≥2.

Let T(x)=(1−|x|)_+, m=k−1 and
```
 J(t)=∫_[1/(1+sqrt(1−t))]^1 A(1−A)/(1−t A)^2 dA.
 P(N_H=k) = 1[k=1]/(ζ(2)H²) + 4/(ζ(2)H⁴) ∫_0^∞ T(r−m) J(r/H²) dr.
```
Hence, uniformly for 2≤k≤floor(H),
```
 ζ(2) P(N_H=k) = 1/(3H⁴) + (k−1)/(3H⁶) + O(k²/H⁸).
 ζ(2) P(N_H=1) = 1/H² + 1/(6H⁴) + 1/(18H⁶) + O(H⁻⁸).
```
In particular if K=K(H)→∞ with K≤floor(H), conditional on 2≤N_H≤K the distribution on that whole bank is within O(K/H²) in total variation of the discrete uniform law.

### Why higher rows cannot interfere

Choose a shortest primitive vector in the sup norm, using square symmetry to write v=(a,b), 0≤b≤a. By Minkowski a≤1. If a≥1/H, then the determinant-one slice w_y=(1+b w_x)/a contains the portion −H≤w_x≤0 of the square (the lower w_y bound is automatic). Hence it contains at least floor(H/a)≥floor(H) points of the arithmetic progression of spacing a, all primitive. Together with v this rules out every k≤floor(H). If a<1/H, there is at most one primitive vector up to sign with that norm bound (because the determinant of two distinct such directions is less than 2/H²<1). Also every determinant with v and a vector in the square has magnitude at most H(a+b)<2. Only the first positive transverse row can contribute.

### Mixing over the row length

Unfold v with primitive Siegel density, leaving an independent uniform shear modulo one. Fold the square symmetries and signs as in the [single-address computation](https://github.com/eliottcassidy2000/math/blob/a5f0b443fbdc86ce5cc5bd6925825f84ccf5c4c1/05-knowledge/results/shannon_erdos699_one_address_all_budget_cusp_law_20261211.md), then scale A=Ha, B=Hb. The density is 4/(ζ(2)H²) dA dB over 0≤B≤A≤1. For A+B≤1 no transverse row enters, and the triangle has area 1/4. In the rest, the row length r measured in lattice steps solves
```
 r=(H²/A)(1−(1−A)/B),   B=(1−A)/(1−rA/H²).
```
A uniformly shifted interval of length r contains exactly m integers with probability T(r−m), almost surely in the shear. With t=r/H², the condition B≤A is A≥1/(1+sqrt(1−t)). The Jacobian is A(1−A)/(H²(1−tA)²). This gives the formula; its compactly supported integrand has t≤1/H in the full stated range.

We have J(0)=1/12. Its derivative at zero is 2∫_(1/2)^1 A²(1−A)dA − (1/8)(1/4)=1/12. Taylor's uniform error is O(t²). The triangular read centered at m≥1 has mass 1 and first moment m; the half-triangle at m=0 has mass 1/2 and moment 1/6. Substitution gives all stated corrections. The proof never supposes a prime witness or uniform arithmetic transfer for H growing with n.

### Numerical coefficient check
```javascript
// Execute as the body of a nullary function. Coefficients should approach
// 1/18, 1/3, 2/3, 4/3 at k=1,2,3,5 in that order.
const z=Math.PI**2/6;
function J(t){
 const a=1/(1+Math.sqrt(1-t)), M=1000,h=(1-a)/M;
 let v=0;for(let i=0;i<M;i++){const x=a+(i+.5)*h;v+=h*x*(1-x)/(1-t*x)**2;}return v;
}
function prob(H,k){
 const m=k-1,M=200,lo=Math.max(0,m-1),hi=m+1,d=(hi-lo)/M;
 let v=0;for(let i=0;i<M;i++){const r=lo+(i+.5)*d;v+=d*(1-Math.abs(r-m))*J(r/H**2);}
 return (m===0?1/(z*H**2):0)+4*v/(z*H**4);
}
return [8,12,20,40].map(H=>[H,...[1,2,3,5].map(k=>{const p=prob(H,k),first=k===1?1:0,b=k===1?1/6:1/3; return (p*z*H**4-first*H**2-b)*H**2;})]);
```

## Synthesis with Weil: a single dilogarithm generates the cumulative law

Let e=H⁻² and F(x)=ζ(2) P_1(2/√x), with F(0)=0. Here P_1 uses the budget λ, not the square half-side. The exact single-address shear calculation, with r=t/x, gives F(x)=x+4∫_0^x(x−t)J(t)dt for 0<x<1. Thus F''(t)=4J(t). Taking a second finite difference of this identity gives
```
 ζ(2) Pr(N_H=k) = F(ke)−2F((k−1)e)+F((k−2)e)   (2≤k≤floor(H)),
 ζ(2) Pr(N_H≤k) = F(ke)−F((k−1)e)              (1≤k≤floor(H)).
```
The cumulative identity telescopes from the k=1 case, as N_H≥1. [Weil's sum for the one-address law](https://github.com/eliottcassidy2000/math/commit/f35d4ac7e8618028dadfd2f20faf3e8b101431f1) now evaluates this entire count bank at once: F(x)=2∑_(j≥1) x^j/[j²(j+1)]. The probabilities are finite differences of the same dilogarithmic function, not separate integrals for each multiplicity.
