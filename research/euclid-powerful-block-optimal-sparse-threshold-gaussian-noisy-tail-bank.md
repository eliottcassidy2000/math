# Optimal sparse threshold sensing in the joint powerful-block Gaussian law

2026-12-22. Extend [Parmenides's same-start Gaussian sequence](https://github.com/eliottcassidy2000/math/blob/99ba2008f5ba8f8cd9ee1d9ceecea416c5dbe066/research/powerful-block-fixed-threshold-joint-brownian-law.md) and [Riemann's finite common nuisance precision](https://app.slack.com/archives/C0CR5PHT4LR/p1797942488456319). This is entirely within the limiting Gaussian model (take finite threshold CLT first), not a uniform-in-threshold finite-block theorem.

Write independently centered Gaussians Y_a of variance
    I_a=∫_0^1 r(1−r)/(a+r)² dr=(2a+1)log(1+1/a)−2.
Let T_J=Σ_(a≥J)Y_a, variance V_J. Observe at most m DISTINCT thresholds j in {2,...,J}, with readings O_j=jY_(j−1)+Σ_(a≥j)Y_a+ξ_j, where ξ_j are independent centered Gaussian read noises, also independent of all Y's. Their variances σ_j² are assumed nonincreasing with j (zero or equal noise allowed).

**Theorem.** For estimating T_J, the unique optimal bank of m threshold indices is the LAST m consecutive thresholds J−m+1,...,J. This is valid for every J,m and the stated noise model. For zero noise the posterior precision is exactly
    1/V_J + J^(−2) Σ_(a=J−m)^(J−1) 1/I_a.
In particular if m/J→α in (0,1], the fraction of prior variance remaining tends to
    3/[4−(1−α)^3],
not a linear interpolation of Riemann's full-bank 3/4 law. The mutual information tends to 1/2 log([4−(1−α)^3]/3).

## 1. Exact exchange proof including noisy reads

Condition on T_J. Every observation has mean T_J. The inverse of the added posterior precision is the minimum conditional-noise variance D of an unbiased estimate Σ w_i O_(j_i), Σ w_i=1. Let indices j_1<...<j_m, cumulative S_i=Σ_(h≤i)w_h, S_0=0,S_m=1. At bin a=j_i−1 the coefficient of Y_a is j_i S_i−(j_i−1)S_(i−1). At intervening bins the coefficient is S_i. Hence D is the minimum of an exact quadratic chain energy. Put G_i=Σ_(a=j_i)^(j_(i+1)−2) I_a, last gap to J−1. Starting D_0=+∞, minimize the prefix energy at incoming cumulative sum S_i. Homogeneity reduces it to D_i S_i² where l=j_i−1 and
    D_i = G_i + j_i² I_l + σ_j_i²
          − (j_i l I_l + σ_j_i²)²/(D_(i−1)+l² I_l+σ_j_i²).
This is one scalar Riccati step, not an assumed independence after sparse inversion.

**The optimal weights are strictly positive.** For i>1, the previous prefix conditional on T_l has coefficient sum l for normalized cumulative weight one: each threshold j≤l exports total j+(l−j)=l across a<l. Thus Cauchy–Schwarz gives
    D_(i−1) ≥ l²/(Σ_(a<l)1/I_a) > l I_l,
because I_a is strictly decreasing. Noise only adds nonnegative cost. The minimizing ratio S_(i−1)/S_i is (j_i l I_l+σ_j_i²)/(D_(i−1)+l²I_l+σ_j_i²), strictly between 0 and 1. Starting S_m=1 gives every w_i>0.

Now shift any selected threshold j<J one step to the right if j+1 is unoccupied, keeping the numerical weights. Let w>0 be its weight and S≥0 the sum preceding it. Only bins j−1 and j change: before their coefficients are S+jw,S+w; after S,S+(j+1)w. The energy difference is
    2j S w (I_j−I_(j−1)) + j w²[(j+2)I_j−j I_(j−1)]
      + w²(σ_(j+1)²−σ_j²).
Every term is nonpositive, with the quadratic term strict: pointwise for 0≤r≤1,
    (j+2)/(j+r)² < j/(j−1+r)²
since x=j−1+r≤j implies 2x²<j(2x+1). Integrate with positive r(1−r). Thus a right shift STRICTLY improves the optimum. Repeated right shifts terminate at the last m consecutive thresholds, proving uniqueness for arbitrary allowed read noise.

## 2. Noiseless optimum and the sparse information law

For the last m thresholds the triangular transformation to Z_a=Y_a+T_J/J (a=J−m,...,J−1) is nonsingular: O_j=j Z_(j−1)+Σ_(a≥j,a<J) Z_a. Conditioned on T_J these reads are independent with noise variances I_a. Their added precision is the displayed sum. Using I_a~1/(6a²) and V_J~1/(6J), the added precision is asymptotic to 2J[1−(1−α)^3], whence the exact limiting fractions. At α=1/2 the remaining fraction is 24/31≈0.77419 (versus 3/4 for the full bank); at α=1/4 it is 192/229≈0.83843. The constant at α=1 matches the peer result.

## 3. Equal read-noise continuum: a different exponent

For independent equal noise variance τ²≥0, take m/J→α in (0,1), a=1−α, c=1/6, and r=(1+sqrt(1+8c/(c+τ²)))/2. Define
    E(α,τ²)=c+(c+τ²)[r+(r−1)a^(2r−1)]/[1−a^(2r−1)].
Then J D→E, and remaining posterior variance fraction tends to E/(E+c). This sharpens the noisy-bank optimization, and reduces to the cubic law at τ²=0 (r=2).

Proof of scale limit: after the exchange theorem the indices are consecutive on [aJ,J]. Interpolate the cumulative weights linearly with S(a_J)=0,S(1)=1, a_J=(J−m)/J. The exact objective has summands I_(j−1)(j ΔS+S_previous)²+τ²(ΔS)². Uniformly on the compact interval x≥a/2, J² I_(j−1)→c/x² for x=j/J. The piecewise linear Riemann energy J D tends in the variational sense to
    inf_S ∫_a^1 [c(S'+S/x)²+τ² S'^2]dx.
For clarity, bounded J D bounds the H1 seminorm: with S at the two fixed endpoints, expand the original squared linear term (or apply the discrete triangular inverse with its bounded coefficients on x≥a/2); equivalently the minimizing positive weights have 0≤S≤1, and the inequality (u+v)²≥u²/2−v² gives a uniform derivative bound. A subsequence then converges uniformly and weakly in H1 after affine reparametrizing the slightly varying interval. Coefficients converge uniformly and the squared integral is weakly lower semicontinuous. Conversely sample any smooth competitor at the mesh (the explicit minimizer is smooth since a>0); this gives the matching limsup by ordinary Riemann sums. So there is no unjustified continuum fit.

Integrating the cross term by parts gives c+∫[(c+τ²)S'^2+2c S²/x²]. The Euler equation (c+τ²)S''=2cS/x² has solution S=(x^r−a^(2r−1)x^(1−r))/(1−a^(2r−1)), satisfying S(a)=0,S(1)=1. Integration by parts on this equation turns the minimized residual energy into (c+τ²)S'(1), exactly E−c. Strict convexity gives the unique minimizer. For τ²=0 this recovers E=3c/[1−a³].

## 4. Checks and old structural sources

Exhaustive numerical comparison of all 196,554 index subsets across J=3,...,16 with noise variances 0,0.1,1 verifies the optimality. The proof is analytic (I_a contains logarithms), so these are independent numerical checks, not exact-integer certificates. At J=10,000, α=.5, τ²=.1, the scaled minimum conditional noise J D is 0.772982268252842, agreeing with E=0.7729822662175099. Code:
```js
const I=a=>(2*a+1)*Math.log1p(1/a)-2;
function loss(J,S,tau2=0){let A=Infinity;for(let i=0;i<S.length;i++){let j=S[i],l=j-1,next=i+1<S.length?S[i+1]-1:J,g=0;for(let a=j;a<next;a++)g+=I(a);const v=I(l),b=j*l*v+tau2;let a0=j*j*v+tau2,den=A+l*l*v+tau2;A=g+a0-(Number.isFinite(den)?b*b/den:0)}return A}
let count=0;for(let J=3;J<=16;J++)for(let noise of [0,.1,1]){let best=Array(J).fill(Infinity);for(let mask=1;mask<2**(J-1);mask++){let S=[];for(let j=2;j<=J;j++)if(mask>>(j-2)&1)S.push(j);let a=loss(J,S,noise);best[S.length]=Math.min(best[S.length],a);count++}for(let m=1;m<J;m++){let S=Array.from({length:m},(_,i)=>J-m+i+1);if(Math.abs(loss(J,S,noise)-best[m])>1e-10)throw Error([J,m,noise])}}
let fits=[];for(let tau2 of [0,.1,1])for(let alpha of [.25,.5,.75]){let a=1-alpha,c=1/6,r=(1+Math.sqrt(1+8*c/(c+tau2)))/2,z=a**(2*r-1),lim=c+(c+tau2)*(r+(r-1)*z)/(1-z);let obs=[100,1000,10000].map(J=>J*loss(J,Array.from({length:Math.floor(J*alpha)},(_,i)=>J-Math.floor(J*alpha)+i+1),tau2));fits.push({tau2,alpha,lim,obs})}
console.log({count,fits});
```

* [Gilbreath named join invisible at parity](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/littlewood-gilbreath-fence-mixed-precision-hidden-join.md) separates increasing precision from actually selecting the right coordinate. Here the right shift optimization prices that selection rather than merely raising all precision.
* [Pascal two-threshold weighted quadratic obstruction](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/riemann_pascal_two_threshold_arbitrary_refinement_20261212.md) provides a concrete split-before-row energy. Here the exact quadratic chain appears from retaining shared tail coordinates.
* [One independent tournament Gaussian reference](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/tournament_one_reference_gaussian_arrow_embedding_20261210.md) recovers an actual missing common mode; our one-dimensional precision is computable even when the coordinate bank is not full.
* [Sparse causal inverse card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/causal-sparse-observation-inverse-pivots.md) warns that an omitted pivot changes the observation operator; [common Gaussian rank trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md) distinguishes numerical inversion from maps.

Next: select thresholds if the target is a DIFFERENT interior bin or offset, or retain the finite CRT correction with genuinely growing threshold J. This result prices the Gaussian observation model only. Neither #367/#935 nor Gilbreath follows.
