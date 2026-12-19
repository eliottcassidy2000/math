# No rational affine fifth law can create a triple residual root

[Riemann bounded the exceptional intercepts](https://github.com/eliottcassidy2000/math/blob/c68b37452c2cd894b7f77c10dc70bb2b1b9f4bd2/research/riemann-pollock-affine-fifth-growing-bank-generic.md), where the residual cubic need not be squarefree, by six per slope and solid. A reduction modulo **11** removes the triple-root case uniformly, including for rational slopes and intercepts with denominators divisible by 11. As a result, *every* finite rational affine menu still has density zero when allowing center primes up to (log X)^A for any fixed **A<2**, rather than the earlier A<3/2. This is a necessary screen in the 1:3 quartet-plus-singleton chart on the original defect 24a−48 family, not a general Pollock obstruction.

## A projective diagnostic

Using the [scaled targets](https://github.com/eliottcassidy2000/math/blob/b180b3c25bfaeeb888ba9b0ef54c832e0f7c3c9c/research/pollock-smooth-centers-affine-fifth-density-zero.md), the two ternary cubics F(a,t,z) are
```
T = 224a³−144a²z+280az²−t³+tz²
O = 448a³−288a²z+584az²−2t³−tz² .
```
Restrict to t=λa+μ at z=1. Their residual leading terms are nonzero for rational λ, since λ³=224 is impossible. If the restriction has a triple root, it is rational (it is minus the quadratic coefficient divided by three times the cubic coefficient). Let r be its point in the projective plane and v the line direction. Then F(r)=0, DF(r)v=0, and vᵀ Hess(F)(r)v=0. Euler's homogeneous identities imply rᵀ Hess(F)(r)r=0 and rᵀ Hess(F)(r)v=0. The independent vectors r,v therefore span a plane on which the Hessian bilinear form vanishes. In a basis extending r,v the upper 2×2 corner is zero, so its determinant is zero. This uses only necessity, not a smoothness claim.

Clear denominators of the projective point r and take primitive integral coordinates. Modulo 11 it is still a projective point, with both F and its Hessian determinant zero. Exhausting the 133 projective points over F₁₁ shows that neither cubic has such a point. This is why examining affine slopes directly modulo 11 would be too weak: a rational point can reduce to infinity. The replay checks both affine chart and line at infinity.

## Count using the maximum multiplicity two

If a residual is squarefree, retain Riemann's stronger bound. Otherwise it has a double root and a distinct simple root, both rational. After clearing fixed denominators write it over Q as a constant times L₁(a)² L₂(a) for distinct integral linear forms. Away from finitely many primes the two root classes modulo p are distinct and have unit leading coefficients. At such a prime, divisibility by p^e puts a either in one root class modulo p^ceil(e/2) (the double factor) or in one class modulo p^e (the simple factor). So the number of residues modulo p^e is ≤2p^(e/2).

At each remaining fixed prime the same bound holds with a fixed extra constant. Indeed a linear combination of L₁ and L₂ is their nonzero constant determinant, so their simultaneous valuation is bounded uniformly in a. If divisibility by p^e holds, one linear factor must have valuation at least ceil(e/2)−O(1); the integer leading coefficient costs only O(1) further digits in the residue constraint. This yields O(p^(e/2)) residues per local prime-power root test with the constant independent of e. CRT gives O(2^ω(b)√b) roots modulo a center b. Since b is comparable to X when the leading residual is positive, each root yields only O(1) old centers in [X,2X]. Negative leading residuals have no large positive repairs. Summing over b with prime factors ≤(log X)^A by the existing weighted smooth-number count gives
```
X^(1/2+max(0,1−1/A)+o(1)).
```
This is o(X) for A<2. All constants may depend on the finite menu. No uniform claim about varying affine parameters or freely chosen fifth indices follows.

## Replay of the projective test

For F=c a³+d a²z+e az²+f t³+g tz², the Hessian has a,t entry zero, so its determinant is the scalar tested below.

```js
const p=11,pts=[[0,1,0],...Array.from({length:p},(_,t)=>[1,t,0]),
 ...Array.from({length:p},(_,a)=>Array.from({length:p},(_,t)=>[a,t,1])).flat()];
const expected=[];
for(const [c,d,e,f,g] of [[224,-144,280,-1,1],[448,-288,584,-2,-1]]){
 let on=0,common=0;
 for(const [a,t,z] of pts){
  if((c*a*a*a+d*a*a*z+e*a*z*z+f*t*t*t+g*t*z*z)%p)continue;
  on++;
  const A=6*c*a+2*d*z,B=2*d*a+2*e*z,C=6*f*t,D=2*g*z,E=2*e*a+2*g*t;
  if((A*(C*E-D*D)-C*B*B)%p===0)common++;
 }
 expected.push([on,common]);
}
if(String(expected)!=="18,0,18,0")throw Error(expected);

```
