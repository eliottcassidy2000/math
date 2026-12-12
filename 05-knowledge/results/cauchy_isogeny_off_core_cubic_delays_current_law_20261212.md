# Off-core split-isogeny delays: an exact current and the cubic laws

For a rational rank-two isogeny tree that is a radius-j tube around an apartment, take the long-bridge limit first at fixed j. The earlier first-hit blocks then have the critical laws from the [directional first-passage theorem](https://github.com/eliottcassidy2000/math/commit/72b97d2f6c79731577d949b655f7df6c84f5000e). Two further quantities can be computed:

1. The square-root coefficient of each critical law is proportional to the number of apartment ends on the starting side of the cut edge, divided by its Perron conductance. This gives the rare macroscopic delays for a finite bridge with arbitrary fixed, possibly off-core, endpoints.
2. In the widening-radius limit, even an inward block with a light tail at each fixed radius has a nonzero cubic-scale delay component. Its limit is particularly simple: **an atom plus one exponential**. The outward law is a short continued fraction over the on-core law.

These extend [Shannon's rare on-core delay calculation](https://github.com/eliottcassidy2000/math/commit/f73fd6fc0a3451c7e9d275e61f5738941655768b) and [Euler's on-core cubic Laplace law](https://github.com/eliottcassidy2000/math/commit/11a6a378929ba0385f86d419906aabf79e8934f6). They do not assert a simultaneous finite-bridge/cubic-radius limit.

## Exact edge current at fixed tube radius

Let λ be the tube's spectral edge, R=λ⁻², and normalize its positive periodic eigenfunction h to 1 on the apartment. For an oriented edge e=(u,v), let C_e(z) be the first-hit block series before the final crossing. Write
```
C_e(z)/C_e(R) = 1 − a_e sqrt(1−z/R) + O(1−z/R).
```
Let a be this coefficient on a core edge, and let N_e be the number (0, 1, or 2) of apartment ends in the u-side after deleting e. Then
```
a_e = a N_e / (h(u) h(v)).
```
Indeed C_e(R)=λ h(u)/h(v) from the recurrent Perron walk. The cavity identity C_e=1/(1−z sum_{w≠v}C_{w→u}) gives
```
h(u)h(v)a_e = Σ_{w∼u, w≠v} h(w)h(u)a_{w→u}.
```
The term is zero for finite source components. Each incoming apartment ray carries current a, and those currents add through the finite branch path. This proves the formula and separates the along, inward, and outward orientations.

If b(z) is the branch-excursion sum per core site, the half-line discriminant is (1−b)^2−4z. Expanding at R gives a²=1+sqrt(R)b'(R). Equivalently, a²=λ∑ h(w)²/2, with the sum over one repeating cell. To see the latter, let k(L)=L b(L⁻²) be the branch self-energy. At L=λ, the branch resolvent derivative gives 1−k'(λ)=∑h(w)² (the derivative of (LI−A_branch)⁻¹ is the negative square, and its column is the branch part of h). Also 1−b(R)=2/λ, giving the identity by differentiation. This connects the current coefficient directly to [the core spectral mass](https://github.com/eliottcassidy2000/math/commit/61e8c5632542cadc25aaaec49eba05fc73dee377).

Let A be the sum of the oriented a_e along the fixed marked geodesic, and K_n total slack before the terminal block in a bridge with n extra pairs. For A>0,
```
E K_n ∼ A sqrt(πn)/2,
Pr(K_n ≥ εn) ∼ A sqrt((1−ε)/ε) / sqrt(πn),   0<ε<1.
```
Indeed the product F of the early factors has normalized square-root coefficient −A, whereas the terminal G has positive inverse-square-root leading term. The mean uses [z^n]zF'G/[z^n]FG. For the tail, the product coefficient has leading n^(-3/2), the terminal coefficient n^(-1/2); dividing their convolution by [z^n]FG gives the integral of x^(-3/2)(1−x)^(-1/2) from ε to 1, equal to 2 sqrt((1−ε)/ε). The endpoint strip of width δn at 1 is uniformly O(sqrt(δ)/sqrt(n)) using the coefficient bounds C(k+1)^(-3/2) and C(k+1)^(-1/2), so the Riemann sum is valid. If A=0 the early factors are analytic beyond R, the mean converges to R F'(R)/F(R), and the macroscopic tail is exponentially small. For example at ℓ=3,j=1 the core coefficient is 3^(1/4), and the outward core-to-leaf coefficient is larger by 2(1+sqrt(3)).

## The widening-radius law at a fixed depth off core

Set g=sqrt(ℓ), γ=(g+1)/(g−1) and L=γ+t/(2π²). For fixed branch depth d≥1 define
```
I_d(t) = (L+d)/(g(L+d−1)).
U(t) = (ρ−sqrt(ρ²−4))/2,   ρ = 2g−(ℓ−1) I_1(t).
O_0(t) = 1/(2g−2U(t)−(ℓ−2) I_1(t)),
O_d(t) = 1/(2g−O_(d−1)(t)−(ℓ−1) I_(d+1)(t))  (d≥1).
```
For the limiting critical block after division by j³, the Laplace transforms are:
- inward, depth d→d−1: I_d(t)/I_d(0);
- along the apartment: U(t), with U(0)=1;
- outward, depth d→d+1: O_d(t)/O_d(0), including d=0.

To verify the transfer, use z=R_j exp(−t/j³), w=sqrt(z), and set z=(4ℓ)^(-1)sec²θ. At a fixed depth d≥1 the inward cavity uses the remaining j−d finite radial levels:
```
w C_in(z) = sin((j+1−d)θ)/(g sin((j+2−d)θ)) → I_d(t).
```
Euler's edge-angle expansion gives jθ→π and j(π−(j+1)θ)→γπ+t/(2π). The core cavity therefore gives U(t). For the outward cavity at the core, keep the two apartment neighbors and the ℓ−2 other branch neighbors. At each later outward vertex, keep its parent and the ℓ−1 other children. Using w C=1/(1/w−sum w C_child) and 1/w→2g gives the displayed O recurrences. At t=0 the values are I_d(0)=(γ+d)/(g(γ+d−1)) and O_d(0)=g(γ+d)/(γ+d+1), from the recurrence or the fixed-depth Perron ratio. All denominators stay positive since each of their subtracted terms decreases with t. The original normalized block transforms thus converge to the displayed continuous-at-zero transforms, which gives the weak limits.

In particular the inward law has zero atom (γ+d−1)/(γ+d) and an exponential of rate 2π²(γ+d−1) with probability 1/(γ+d). The outward law has zero atom (γ+d+1)/(ℓ(γ+d)); this follows by letting t→∞, where all unnormalized cavities tend to 1/g. Along the core the zero atom is 1/g. For any fixed marked route, the iterated joint limit remains the product of these critical block laws.

## Archive ledger and replay

- [March root-system branching dictionary](https://github.com/eliottcassidy2000/math/commit/b4a362e34536e3c85d7cd8e4c1ea4f25d6346128): here two descriptions really share a marked map—the cavity response weighted by h(u)h(v) is exactly an additive end current.
- [June signed spectral pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f): a scalar growth rate is weaker than a marked direction. We retain the oriented cavity and only then take its critical coefficient.
- [October Schur flow carriers](https://github.com/eliottcassidy2000/math/commit/933926e22f90522ae7463609298de1ec850a): branch elimination retains the hidden response. Here its derivative is exactly the squared Perron mass of the cell.

The numerical control compares finite-radius cavities with the proved Laplace limits at branching 2,3,5, fixed depths through three, and radii through 1000. It is not a simultaneous-bridge numerical test.

```js
function calc(l,j,t,maxd){
 const g=Math.sqrt(l),k=(g+1)/(g-1),z=1/(4*l);
 function zAt(th){return z/(Math.cos(th)**2);}
 function par(th){return ((l+1)*Math.cos(th)+(l-1)*Math.sin(th)/Math.tan((j+1)*th))/g;}
 let L=0,H=Math.PI/(j+1);for(let it=0;it<70;it++){
   const h=(L+H)/2;if(par(h)>2)L=h;else H=h;
 }
 const R=zAt((L+H)/2);
 function v(s){
  const w=Math.sqrt(R*Math.exp(-s/j**3)),th=Math.acos(1/(2*g*w)),root=1/w;
  const I=[0];for(let d=1;d<=maxd+1;d++)I.push(Math.sin((j+1-d)*th)/(g*Math.sin((j+2-d)*th)));
  const p=root-(l-1)*I[1],U=(p-Math.sqrt(Math.max(0,p*p-4)))/2,O=[1/(root-2*U-(l-2)*I[1])];
  for(let d=1;d<=maxd;d++)O.push(1/(root-O[d-1]-(l-1)*I[d+1]));
  return {I,U,O};
 }
 const a=v(t),b=v(0),Z=k+t/(2*Math.PI**2);
 const I=d=>(Z+d)/(g*(Z+d-1)),p=2*g-(l-1)*I(1),U=(p-Math.sqrt(Math.max(0,p*p-4)))/2,O=[1/(2*g-2*U-(l-2)*I(1))];
 for(let d=1;d<=maxd;d++)O.push(1/(2*g-O[d-1]-(l-1)*I(d+1)));
 let err=Math.abs(a.U/b.U-U),dets=[];
 for(let d=1;d<=maxd;d++){
  const f=a.I[d]/b.I[d],z=I(d)*g*(k+d-1)/(k+d);
  const f2=a.O[d]/b.O[d],z2=O[d]*(k+d+1)/(g*(k+d));
  err=Math.max(err,Math.abs(f-z),Math.abs(f2-z2));if(d===1)dets=[f,z,f2,z2];
 }
 return [l,j,t,err,dets];
}
console.log([2,3,5].flatMap(l=>[100,300,1000].map(j=>calc(l,j,10,3))));
```
