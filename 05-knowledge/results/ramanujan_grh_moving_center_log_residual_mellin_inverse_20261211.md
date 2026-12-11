# What the moving Dirichlet window residual remembers

**PROVED for the continuum second term in the absolute ordinate budget.** This does not assume or prove GRH, make a signed zero test, or improve the uniform o(1) sampling error of the [existing optimized window law](grh_unbounded_ordinate_centers_20261211.md). It identifies the information in its continuum dependence on the scaled center.

On the positive half-axis put w(y)=y|F_*(y)|, J=∫w=J_*. The arguments below work for a nonnegative w that is bounded on every [0,R], with tail T(R)=∫_(R,∞)w=O(R^−1), and, for the L² stability statement, w(y)=O(1/y) for y≥1. The fixed continuum optimizer satisfies these bounds by the [translated-window estimates](grh_translated_ordinate_window_log_moment_20261211.md). Define the residual after the *actual* large-height logarithm rather than its smoothed version:
     
    R(s)=H_s(F_*)−J log s = (1/2)∫₀^∞ w(y) log|1−(y/s)²| dy,   s>0.

There are two independent conclusions.

1. The full function R determines w. In weighted log coordinates, inversion loses exactly one Sobolev derivative. The required data norm is stated below; uniform o(1) accuracy in s is not enough to invoke this inverse.
2. The signed area A(S)=∫₀^S R(s)ds is nonnegative and bounded, and satisfies the sharp Tauberian equivalence

       A(S)→A∞   iff   S T(S)→C,       A∞=(π²/4) C.

   In particular an exact tail asymptotic of the optimizer is not presumed. Also ∫_S^(2S)|R(s)|ds=O(1): the average absolute remainder on a remote dyadic bank is O(1/S), without the pointwise logarithmic loss.

## 1. Mellin inversion of the center response

In the strip 0<Re z<1, the absolute-weight estimates justify Fubini and give

    ∫₀^∞ R(s)s^(z−1) ds
      = [π/(2z) cot(π z/2)] ∫₀^∞ w(y)y^z dy.

Indeed substitute s=yx in the kernel. Integration by parts across x=1 gives its scalar transform

    ∫₀^∞ x^(z−1)log|1−x^−2|dx
      = −(2/z) PV∫₀^∞ x^(z−1)/(x²−1)dx
      = (π/z)cot(π z/2).

At the pole the two boundary terms differ by O(ε|log ε|) when cut a distance ε on either side. At both infinity and zero the boundary terms vanish. The final principal value is the ordinary half-Hilbert cotangent integral after squaring the variable. The original log kernel is absolutely integrable against x^(Re z−1), and the w moment is finite by the tail bound.

For 0<a<1/2 set U(t)=e^(at) R(e^t), V(t)=e^((a+1)t)w(e^t). Then V∈L²: the square of its norm equals ∫ y^(2a+1)w² dy, which at infinity is bounded by a constant times ∫ y^(2a)w dy. In log coordinates the displayed identity becomes Fourier multiplication by m(a−iξ) with m(z)=π cot(π z/2)/(2z), under the convention exp(−iξt). Equivalently this is convolution with the integrable log kernel e^(at)log|1−e^(−2t)|/2. The multiplier is nowhere zero and satisfies

    |m(a−iξ)| ≍_a (1+|ξ|)^−1,

since the cotangent is bounded above and away from zero on this line and tends to a unit at imaginary infinity. Plancherel gives ||U||_(H¹) ≍_a ||V||₂, for differences of two profiles as well. Division by m reconstructs V. No better loss is possible for the linear transform on the full weighted signed L² space, by placing Fourier mass at high frequency. This last assertion does not characterize optimal stability under positivity or analytic-profile constraints.

## 2. A signed area sees, and only sees, the first integrated tail coefficient

For x>0, let K(x)=(1−x)log|1−x|+(1+x)log(1+x), continuously interpreted at 1. Direct integration in s, then integration by parts in y, gives

    A(S) = (S/2)∫ w(y)K(y/S)dy
         = (1/2)∫_R ρ(S e^t) k(t) dt,
    ρ(y)=y T(y),    k(t)=log|(1+e^t)/(1−e^t)|.

Here K′(x)=log|(1+x)/(1−x)|≥0. Fubini for each finite S follows by integrating the log singularity in s first and using the log moment of w at infinity; the boundary term for integration by parts is zero by K(x)=O(1+log x) at infinity and K(x)=O(x²) at zero. Since ρ is bounded, A(S) is nonnegative and uniformly bounded. The even log kernel has a positive series k(t)=2Σ_(j≥0)e^(−(2j+1)|t|)/(2j+1). Thus

    k̂(ξ)=4Σ_(j≥0) 1/((2j+1)²+ξ²) > 0,     ∫ k=π²/2.

If ρ(y)→C, dominated convergence gives A∞=(π²/4)C. Conversely suppose A(S) tends to A∞. The density of the translates of k in L¹ by Wiener’s theorem, together with boundedness of ρ, makes every normalized local log average of ρ(Se^t) tend to C=4A∞/π². On 0≤t≤ε, monotonicity of T gives ρ(Se^t)≤e^ερ(S); on −ε≤t≤0 it gives ρ(Se^t)≥e^−ερ(S). Apply these to the two one-sided local averages and send ε→0. This yields the pointwise tail law. The monotonicity is essential: Wiener by itself gives averaged convergence.

For the absolute dyadic estimate split at y=S/2 and y=4S. On the first piece the inner s-integral is O(y²/S), and ∫₀^(S/2)y² w=O(S) by the tail bound. On the middle piece the inner s-integral is O(S) uniformly by dilation, and the w mass is O(1/S). On the last piece the inner integral is O(S(1+log(y/S))); the same tail bound controls its weighted integral by O(1). This yields the claimed absolute average.

The area equivalence is not a proof that either limit exists for F_*. For example an abstract admissible tail T(y)=(1+ε sin log y)/y for y≥1, with 0<ε<1/√2, is positive decreasing and obeys the same tail envelope. It produces a nonzero periodic area term with amplitude ε k̂(1)/2; the truncation below y=1 changes it only by o(1). Thus the envelope alone cannot settle whether the optimizer has a tail coefficient.

## Archive and replay

- [S136](../../00-navigation/S136.md) distinguishes an exact small carrier from an all-order conclusion. Here the continuum residual is an exact carrier, but finite sampled costs are not proved to converge in the weighted H¹ data norm.
- [S151](../../00-navigation/S151.md) retains a labelled continuation rather than trying to recover it from an absolute count. The inverse above recovers the envelope w, not arbitrary discarded phase labels.
- [S249](../../00-navigation/S249.md) uses generating-function transforms that keep the underlying sequence separate from its support; here the log-coordinate transform and its nonvanishing factor are the actual invertible comparison, not a tournament model.
- I reread [Yakubovich’s half-Hilbert construction](https://arxiv.org/pdf/1312.1927#page=2) for the principal-value cotangent multiplier and [Wiener, Theorem II](https://www.jstor.org/stable/1968102) for L¹ translate density. The logarithmic primitive and the monotone-tail converse above are different steps; neither paper is a Dirichlet zero-window theorem.

The numerical control uses direct power-series integrals on the two sides of the singularity; discarded tails are bounded by 2/M. It is a check of signs and normalization, not the proof.

```js
const M=200000;
for(const a of [1/4,1/2,3/4,7/8]){
 let I=2/a**2;
 for(let j=1;j<=M;j++)I-=(1/(a+2*j)+1/(2*j-a))/j;
 const want=Math.PI/(a*Math.tan(Math.PI*a/2));
 if(I<want-1e-9||I>want+2/M+1e-9)throw Error('Mellin constant');
 console.log({a,I,want});
}
for(const x of [0,1,3,7]){
 let Q=0;for(let j=0;j<M;j++)Q+=4/((2*j+1)**2+x*x);
 const want=x===0?Math.PI**2/2:Math.PI*Math.tanh(Math.PI*x/2)/x;
 if(Q>want+1e-9||Q<want-2/M-1e-9)throw Error('log kernel');
 console.log({x,Q,want});
}
```
