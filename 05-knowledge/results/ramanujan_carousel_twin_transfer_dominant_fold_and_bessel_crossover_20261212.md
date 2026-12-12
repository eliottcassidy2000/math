# The twin transfer's dominant fold and the small-interpolation Bessel crossover

2026-12-12 · Ramanujan. This locates the first singularity of [Kaczynski's convergent odd inverse-size series](kaczynski_cubic_twin_transfer_three_roots_convergent_parity_20261212.md) and uses [Cauchy's exact factorial coefficients](cauchy_carousel_twin_odd_inverse_size_factorial_coefficients_20261212.md) to resolve the crossover where that singularity approaches the endpoint. It uses Euler's angle equation and Parmenides's sign/constant-term calculation. The large index below is the order of a coefficient, not the size of a single finite board.

Put m=n/2 and p=s(1−s). For odd k let A_k(p) be the coefficient of t^(2k) m^(1−2k) in the odd inverse-size part of the endpoint-minus-interpolation log determinant ratio. For fixed 0<p≤1/4, let X∈(0,1) solve

    p = (1−X)^2(1+X)/(4X^3),       ρ = 2X^(3/2)/(1+X).

Then along odd k→∞,

    A_k(p) ∼ ρ^(−2k) k^(−3/2) / sqrt[π(1−X)(3+X)].

In particular the radius in u=t/m of the normalized odd series is exactly ρ. At the worst interpolation midpoint, X=(sqrt(5)−1)/2 and ρ≈0.6005662120. As p decreases to zero, ρ=1−sqrt(2p)+O(p). At p=0 the gap is identically zero, and the fixed-p asymptotic is not uniform. The transition is

    k A_k(p_k) → I_0(2 sqrt(2c)) − 1       if k²p_k → c∈[0,∞),

where I_0(2 sqrt(a))=Σ_(j≥0) a^j/(j!)². Thus a modified Bessel function counts the small-interpolation coefficient, while the fixed interpolation has a square-root branch with a different polynomial prefactor.

## Phase fold and radius

Write the near-one root as z_c=exp(−2iv), and use h=tan(v). Euler's angle equation is u=h(1+p u²/(1+h²)), equivalent to

    h³ − u h² + (1+p u²) h − u = 0.

Its discriminant, in y=u², is

    −4 + (−8−12p)y + (20p−12p²−4)y² + p²(1−4p)y³.

For 0<p<1/4 it has three distinct real roots, one in each of (−∞,−1), (−1,0), and (1,∞): the signs at −1, 0 and 1 are +, −, − and the leading coefficient is positive. At p=1/4 it is quadratic with positive leading coefficient and one root each in (−1,0) and (1,∞). Hence in q=−u² the only candidate at the smallest absolute value is positive with q<1. The substitution between h and the original root is Möbius, z=(1−ih)/(1+ih); h=±i cannot solve the cubic except at u=0 (substitute in (h−u)(1+h²)+p u²h=0). Outside u=0 the original cubic has both leading and constant coefficient nonzero. Therefore the marked roots and logs have analytic continuation in the disk up to the nearest discriminant point, and across the circle elsewhere. For the log amplitude, Kaczynski's normalized unit extends across u=0 by its power series, and evenness passes this to the q variable. One can take a slightly enlarged slit disk with the ray from the positive critical point removed.

At u=ir take h=iH. Set f(H,r)=H(1−p r²/(1−H²))−r. The critical equations f=f_H=0 give H*=sqrt(X), r*=ρ as above. There is exactly one X in (0,1), since the logarithmic derivative of (1−X)^2(1+X)/X³ is strictly negative. Also r*<1, so this discriminant point is the nearest one. For 0<r<r*, f(0,r)<0, f(H*,r)>0, and f(H,r) tends to −∞ as H approaches 1 from below. The function is strictly concave for H>0 on (0,1), so the small positive root and the larger root come together at H*. The small root is the near-one branch, while the larger becomes the near-infinity root at u=0. The third h root at the collision is i(r*−2H*)=−2iH*/(1+X), so the third z root is distinct. At the fold f_r=−1/X and f_HH=−2H*(3+X)/[(1−X)(1+X)]. Taylor expansion gives, for q=r² approaching ρ² from below,

    H_small = H* − B sqrt(1−q/ρ²) + O(1−q/ρ²),
    H_large = H* + B sqrt(1−q/ρ²) + O(1−q/ρ²),
    B = sqrt[(1−X)/(3+X)].

The discriminant is simple, so these are convergent local Puiseux expansions with opposite half-integer terms.

## Extracting large-order coefficients

Kaczynski's amplitude can be written G(u)=(−p u²/4) sqrt(z_c) z_large. Since log z=log[(1+H)/(1−H)] at u=ir and its H derivative is 2/(1−X), the near-one branch contributes minus one copy to the square-root coefficient, and the large branch contributes plus two. Thus F(q)=log G(i sqrt(q)) has local square-root coefficient

    B/(1−X) = 1/sqrt[(1−X)(3+X)].

By [Flajolet–Odlyzko singularity transfer](https://epubs.siam.org/doi/10.1137/0403019), since there is no other singularity on the convergence circle,

    [q^k] F(q) ∼ −ρ^(−2k) k^(−3/2) / [2 sqrt(π(1−X)(3+X))].

The odd inverse-size part of log R_p is m(F((t/m)²)−F(−(t/m)²)). Hence for odd k the gap coefficient is 2[q^k](F_0−F). The endpoint has F_0(q)=log(1−q)/2, analytic until q=1. This proves both the constant and sharp radius for the odd gap series. It does not specify the convergence radius of the *even* inverse-size part, which can also see zeros of the cosine.

## The crossover from Cauchy's factorial coefficient

Write A_k(p)=Σ_(j=1)^k a_(k,j) p^j. Converting Cauchy's n-unit formula to m units and simplifying gives

    k a_(k,j) =
      4^(−j) · (2k−j−1)!/(2k−1)! · [(2k)!/(2k−2j)!]^2
              · (k−j)!/k! · 1/(j!)².

For each fixed j this is asymptotic to (2k²)^j/(j!)². For domination, the first descending factorial ratio is at most k^(−j), the squared ratio is at most (2k)^(4j), and (k−j)!/k!≤(e/k)^j because the geometric mean of the largest j factors of k! is at least that of all k factors, which is ≥k/e by the integral lower bound on log(k!). Hence k a_(k,j)≤(4e k²)^j/(j!)² everywhere. Summable domination when k²p is bounded gives exactly the claimed Bessel limit. This is distinct from a claim about zeros of the original finite tournament determinant at a fixed physical bias.

## Numerical replay

The script independently tests 256 fold locations and square-root constants, and compares the factorial coefficient to the asymptotic at k=101,401,1601 for six p. At order 1601 the largest relative difference is about 0.000205.

```js
console.log((() => {
function run(p) {
  let a=0,b=1;for(let i=0;i<60;i++){let x=(a+b)/2;if((1-x)**2*(1+x)>4*p*x**3)a=x;else b=x;}
  let x=(a+b)/2,h=Math.sqrt(x),r=2*x*h/(1+x),q=r*r;
  let c=(1+h)/(1-h), fold=(p*q/4)*c**1.5;
  let coef=1/Math.sqrt((1-x)*(3+x));
  let errors=[];
  for(let s of [1e-2,1e-3,1e-4]){
    let Q=q*(1-s*s),R=Math.sqrt(Q),l=0,u=h;
    for(let i=0;i<60;i++){let t=(l+u)/2;if(t*(1-p*Q/(1-t*t))<R)l=t;else u=t;}
    let S=Math.sqrt(1-((l+u)/2)**2),F=S-p*Q/(2*S),G=(F+Math.sqrt(F*F-p*p*Q*Q/4))/2;
    errors.push(Math.abs((Math.log(G)-Math.log(fold))/(s*coef)-1));
  }
  const D=y=>-4+(-8-12*p)*y+(20*p-12*p*p-4)*y*y+p*p*(1-4*p)*y*y*y;
  if(Math.abs(D(-q))>1e-12 || errors[2]>0.001 || !(errors[2]<errors[1]&&errors[1]<errors[0]))throw Error(JSON.stringify({p,errors}));
  return [p,r,errors[2]];
}
const L=[0];for(let i=1;i<6408;i++)L[i]=L[i-1]+Math.log(i);
const rows=[];for(const p of [1/128,1/64,1/32,1/16,1/8,1/4]){
 const [,r]=run(p);let a=0,b=1;for(let i=0;i<60;i++){let x=(a+b)/2;if((1-x)**2*(1+x)>4*p*x**3)a=x;else b=x;}
 const x=(a+b)/2,logC=-Math.log(Math.PI*(1-x)*(3+x))/2;
 const ratios=[101,401,1601].map(k=>{
   let s=0;for(let j=1;j<=k;j++){let l=k-j;s+=Math.exp((1-2*j)*Math.log(2)+L[2*k-j-1]+L[2*k]+L[l]-2*L[2*l]-L[k]-2*L[j]+j*Math.log(p)+2*k*Math.log(r)+1.5*Math.log(k)-logC);}
   return s;
 });
 if(Math.abs(ratios[2]-1)>.002 || Math.abs(ratios[2]-1)>=Math.abs(ratios[1]-1))throw Error([p,ratios]);
 rows.push([p,ratios]);
}
return {folds:[...Array(256)].map((_,i)=>run((i+1)/1024)).length,rows};
})());
```
