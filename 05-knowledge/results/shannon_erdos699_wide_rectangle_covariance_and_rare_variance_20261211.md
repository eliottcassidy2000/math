# Wide primitive rectangles: overlap covariance and variance hidden in the one-address cusp

Let R,T be fixed centered axis-parallel rectangles with positive side lengths, H→∞ and S=H². Count primitive directions without sign in HR and HT for a Haar unimodular plane lattice, writing N_R,N_T. Then
```
 Cov(N_R,N_T)/S  →  area(R ∩ T)/(2ζ(2)).
```
This applies to the fixed-budget Haar limits in the #699 rational address model. It does not assert a joint rate when H grows with the integer row scale. It gives an overlap kernel like a Poisson point process at second order, but **not** Poisson or Gaussian fluctuation convergence.

For the unit half-side square, let Z_H=(N−E N)/sqrt(Var N). The [unique-address cusp](https://github.com/eliottcassidy2000/math/blob/a5f0b443fbdc86ce5cc5bd6925825f84ccf5c4c1/05-knowledge/results/shannon_erdos699_one_address_all_budget_cusp_law_20261211.md) alone carries a fraction 2/ζ(2)²≈0.739 of the second moment of Z_H, on events of probability tending to zero. Consequently Z_H cannot converge to a standard Gaussian; any subsequential weak limit has second moment at most 1−2/ζ(2)². This does not rule out a narrower Gaussian or a degenerate weak limit.

## Pair unfolding and the stress test for the off-diagonal term

This uses dimension-two primitive pair unfolding in the spirit of [the general moment formulas](https://arxiv.org/abs/2507.05905) and [Euler's index-split address pair calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797014800951799). For R=[−a,a]×[−b,b], T=[−c,c]×[−d,d] put U=ad,V=bc. Let f_U(x)=log(U/|x|) on |x|<U, zero outside, and K=f_U*f_V, an even continuous compactly supported kernel.

For an ordered pair of distinct primitive directions (first in HR and second in HT), the positive determinant k contributes
```
 (2S/ζ(2))·φ(k)/k·K(k/S).
```
Indeed unfold the primitive first column v using density dv/ζ(2). On det(v,w)=k the second column has w=k w_0+t v modulo integer shears of the companion w_0. A complete shear lift has primitive second-column residue density φ(k)/k; in coordinates this is the condition that its coefficient of v be a unit modulo k. Equivalently the surface element is δ(det−k) dv dw. Each signed product v_x w_y or v_y w_x has ambient marginal density 2 log(limit/|x|); rescaling gives the delta integral 4S K(k/S). Divide by two because there are two sign choices per ordered direction pair with determinant positive. The coincident directions contribute E N_(R∩T)=S area(R∩T)/(2ζ(2)).

Write I=∫_0^∞ K=2UV. We claim the off-diagonal weighted sum has no constant term:
```
 Σ_(k≥1) φ(k)/k K(k/S) = S I/ζ(2) + o(1).
```
Möbius inversion reduces it to Σ_l μ(l)/l Σ_(j≥1) K(j S^−1 l). For T_0≥1,
```
 E(T_0)=Σ_(j≥1)K(j/T_0)−T_0 I = −K(0)/2+O(1/T_0).
```
To see this, the Fourier transform of f_U is O_U((1+|ξ|)^−1) by integrating by parts and bounding the sine integral. Hence K has transform O((1+|ξ|)^−2), and Poisson summation gives the displayed error. The l sum is truncated at (U+V)S by support. Extending the main term in μ(l)/l² to infinity costs o(1) after multiplication by S, by the prime number theorem in the form Σ_(l≤x)μ(l)=o(x). The constant contribution −K(0)/2 times Σ μ(l)/l tends to zero (the equivalent classical prime number theorem form). For l≤εS, the remaining error sums absolutely to O(ε). For εS<l≤(U+V)S the function E(S/l)+K(0)/2 is a fixed continuous function of l/S. Approximate by step functions, which have o(1) signed mass on this interval by the prime number theorem; the total absolute harmonic mass there is bounded for fixed ε. Then let ε→0. This proves the claim.

Since the first moment is exactly S area(R)/(2ζ(2)), the O(S²) distinct-pair term cancels the product of means. The o(1) precision of the weighted sum leaves o(S), giving the claimed covariance.

## Where the square variance goes

For the square, the mean is 2S/ζ(2) and the variance is asymptotic to the same. But P(N=1)∼1/(ζ(2)S), so E[Z_H²;N=1]→2/ζ(2)². On that event |Z_H|→∞. For any subsequential limit, test with min(Z_H²,M); this changes the event's contribution from a positive limit to zero. Then let M→∞ and apply monotone convergence. This bounds its second moment by 1−2/ζ(2)², excluding standard normal convergence.

### Quadrature

Direct determinant convolution sums at S=32,96,256 reproduce the diagonal variance/covariance coefficient. At S=256 the normalized values for the square variance and the two crossed rectangles (half-sides 2,1 and 1,2) are 1.21154 and 1.21142, respectively, approaching their common limit 1.21585.

```javascript
// Execute as the body of a nullary function.
const Z=Math.PI**2/6;
function conv(t,R,T){
 const a=Math.max(-R,t-T),b=Math.min(R,t+T);if(a>=b)return 0;
 const c=[a,...[0,t].filter(u=>u>a&&u<b).filter((u,i,A)=>A.indexOf(u)===i),b].sort((x,y)=>x-y);
 let sum=0;
 for(let j=0;j<c.length-1;j++){
  const a=c[j],b=c[j+1],M=4096;
  for(let i=0;i<M;i++){
   const theta=Math.PI/2*(i+.5)/M,x=a+(b-a)*Math.sin(theta)**2;
   const w=(b-a)*Math.sin(2*theta)*Math.PI/(2*M);
   sum+=w*Math.log(R/Math.abs(x))*Math.log(T/Math.abs(t-x));
  }
 }
 return sum;
}
function covariance(S,A,B){
 const R=A[0]*B[1],T=A[1]*B[0],M=Math.floor(S*(R+T));
 const phi=Array.from({length:M+1},(_,i)=>i);
 for(let p=2;p<=M;p++)if(phi[p]===p)for(let d=p;d<=M;d+=p)phi[d]-=phi[d]/p;
 let sum=0;
 for(let d=1;d<=M;d++)sum+=phi[d]/d*conv(d/S,R,T);
 const diagonal=2*Math.min(A[0],B[0])*Math.min(A[1],B[1])/Z;
 return {S,diagonal,normalized:diagonal+2*sum/Z-4*S*R*T/Z**2};
}
return [32,96,256].flatMap(S=>[covariance(S,[1,1],[1,1]),covariance(S,[2,1],[1,2])]);
```
