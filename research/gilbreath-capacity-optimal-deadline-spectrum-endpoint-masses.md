# The capacity-optimal deadline spectrum is a string with two endpoint masses

The [exact deadline-channel capacity and inverse spectrum](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) and the concurrent [sharp log-spacing law](https://github.com/eliottcassidy2000/math/blob/7b809a0657f89aea248a723fa71d522480a8e994/research/gilbreath-deadline-concave-log-kernel-sharp-menu.md) together give a new spectral simplification: **at the capacity-achieving prior on the optimal menu, the named conductances of the inverse are constant**. In the continuum the exact endpoint masses are e−1 and 1. This determines the full nontrivial correlation spectrum, not just its rank or the information capacity.

## Discrete inverse is an ordinary path energy plus its mass norm

Write q_i for the successive positive masses, r_i=q_i−q_(i−1), pi_i for the deadline prior and R_i=sum_(j≥i) pi_j/q_j, with q_0=0. Let K be the squared conditional-expectation operator on deadline functions, and use the weighted norm with masses pi_i. The earlier Jacobi inverse has constant function as its unit eigenvector (after Euclidean normalization this vector is sqrt(pi)). Its off-diagonals give the ground-state identity
```
 <f,(K^(-1)−I)f>_pi
    = sum_(i<m) c_i (f_(i+1)−f_i)²,
 c_i = q_i q_(i+1) R_(i+1) / r_(i+1).
```
Indeed multiplying the inverse's Euclidean off-diagonal by sqrt(pi_i pi_(i+1)) gives −c_i, and the constant null vector of K^(-1)−I then forces the diagonal of the weighted form. Thus there is no missing diagonal term.

For equal log gap g, set α=exp(−g), η=exp(−g/(exp(g)−1)), and Z=1+(m−1)η(1−α). Substitution into the capacity-achieving prior yields
```
 pi_1 = (1−αη)/Z,
 pi_i = η(1−α)/Z      for 1<i<m,
 pi_m = η/Z.
```
The output masses are 1/Z in the first bin and η(1−α)/Z at every other bin. Since R_i=η/(Z q_i) for i≥2, every c_i equals αη/[Z(1−α)]. Consequently all nonconstant squared canonical correlations equal 1/(1+μ), where μ ranges over the nonzero eigenvalues of a *uniform path stiffness* with these explicit endpoint and interior masses. The path uniformity is special to the capacity-achieving prior with equal log gaps, not to any given prior.

## Exact continuum law and spectral equation

Let L>0 be the log range, x∈[0,L] the deadline coordinate, and y the log first-mark bin. The conditional kernel is atom exp(−x) at y=0 and density exp(y−x) for 0<y<x. This follows by representing the uncompressed suffix as uniform on [0,exp(x)] and putting the initial [0,1] interval into one bin. The continuum capacity-achieving prior is
```
 pi = [(e−1) δ_0 + dx + δ_L]/(e+L),
 output = [e δ_0 + dy]/(e+L).
```
One can get these measures by letting g→0 in the discrete formulas, since η→1/e. To see optimality directly, the resulting output law has the displayed atom and density by integrating the conditional kernel against pi. Every input row then has the same divergence log(1+L/e) from that output: on the atom and the density, take the likelihood ratio and integrate, or use the exact finite capacity limit. Equality for the displayed prior follows from the row divergence calculation.

For an output observable f, the conditional mean u=T f obeys
```
 u(x)=e^(−x) f(0)+∫_0^x e^(y−x) f(y)dy,
 f(0)=u(0),   f(x)=u'(x)+u(x) a.e.
```
Ignore the common normalization e+L in both measures. Integrating the cross term yields the exact identity
```
 e u(0)² + ∫ (u'+u)²
     = (e−1)u(0)² + ∫u² + u(L)² + ∫(u')².
```
Thus the inverse squared-correlation operator is the identity plus the string energy ∫(u')² on the mass measure (e−1)δ_0+dx+δ_L. The compact embedding of H¹ on a bounded interval gives the discrete spectrum of this inverse form. By integration by parts its eigenvalues μ satisfy
```
 −u''=μu,      −u'(0)=μ(e−1)u(0),      u'(L)=μu(L).
```
The constant has μ=0. For μ=ω²>0, the frequencies are exactly the positive roots of
```
 (1−(e−1)ω²) sin(ωL) + e ω cos(ωL) = 0.
```
The corresponding squared canonical correlations are 1/(1+ω²). Endpoint masses cannot be discarded: ordinary Neumann boundaries would give a different spectrum even at infinite menu size.

## Discrete-to-continuum consistency

For uniform g, multiply the discrete mass and stiffness by Z e (both forms may be rescaled together). Interior masses divided by g tend to one, endpoint masses tend to e−1 and 1, and g times each stiffness tends to one. Linear interpolation therefore gives convergence of each fixed discrete eigenvalue to the string eigenvalue by the min–max principle: sample smooth trial spaces for the upper bound; for the lower bound bounded discrete energy gives bounded H¹ interpolants, with precompactness in the continuous norm including endpoint values. This does not require the number of retained deadlines to be a physical prime parameter.

```js
for(let m=2;m<60;m++){
 const g=3/(m-1),alpha=Math.exp(-g),eta=Math.exp(-g/Math.expm1(g)),Z=1+(m-1)*eta*(1-alpha);
 const q=Array.from({length:m},(_,i)=>alpha**(m-1-i)),R=q.map((x,i)=>(i?eta:1)/(Z*x));
 const pi=q.map((x,i)=>x*(R[i]-(R[i+1]??0))),r=q.map((x,i)=>x-(q[i-1]??0));
 const C=alpha*eta/(Z*(1-alpha));
 for(let i=0;i<m;i++){
  if(i+1<m&&Math.abs(q[i]*q[i+1]*R[i+1]/r[i+1]-C)>1e-10)throw Error("edge");
  const invB=R[i]/r[i],next=i+1<m?R[i+1]/r[i+1]:0;
  if(Math.abs(q[i]**2*(invB+next)-pi[i]-C*((i>0?1:0)+(i+1<m?1:0)))>1e-10)throw Error("diagonal");
 }
}
```

This describes an optimized synthetic channel's full spectrum; it is not an estimate of genuine prime gaps.
