# Integrate the moving Dirichlet center before sampling

**PROVED, unconditionally, for the same fixed profile at every center.** An integral over a whole interval of centers charges the explicit-formula error to its two boundaries. The error does not pay for the interval's length. This transfers the [continuum tail observable](ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md) to actual zero ordinates. It is not a result about the center-by-center infimum, a signed test, or GRH.

Use the normalized real even leading profile F=F_* of the [moving-window law](grh_unbounded_ordinate_centers_20261211.md), let w(y)=|yF(y)| on the full line and J=∫₀^∞w, and use the same primitive character mixture at every center. Let a_χ∈{0,1} be the parity of χ, and let p_χ≥0 be the normalized mixture weights. Write Λ=Σp_χ log(q_χ/(2πL)). Define

    C_L(s)=πL Σ_χ p_χ Σ_ρ w(L Im ρ−s),
    A_L(S)=∫₀^S [C_L(s)−J(Λ+log s)] ds,
    W_S(y)=∫₀^S w(y−s)ds,
    A(S)=∫₀^S [H_s(F)−J log s]ds.

For S≥1 and sufficiently small L,

    A_L(S) = A(S)
      + πL W_S(0) Σ_χ p_χ [ (2a_χ−1)/4 + 2·1_(q_χ=1) ]
      + O_F(L² [1+log(1/L)+Σ_χ p_χ log q_χ+log(2+S)]).

The q=1 term is for the primitive zeta factor only. In particular the error including the displayed correction is O_F(L+L²[1+Λ+log(2+S)]). Integrating the earlier pointwise error instead would introduce a factor S. For fixed conductors one can read the continuum area on e.g. every growing S≤exp(L^−(2−ε)), for any fixed ε∈(0,2); the tested physical heights run to S/L. If S↦L(S) tends to zero and the bound tends to zero, the resulting sample area converges iff S∫_S^∞y|F_*(y)|dy converges, with factor π²/4 as in the continuum theorem. A single sparse sequence of S does not prove a global Tauberian converse. Existence of the optimizer's tail coefficient is still open here.

## Proof

**The two-boundary identity.** By Tonelli the integrated sum is πL times the zero sum with test W_S. In the distribution sense

    W_S′(y)=w(y)−w(y−S),
    W_S″(y)=w′(y)−w′(y−S).

The bounds already used for F_* give w bounded and globally Lipschitz, and ∫log(2+|y|)(w+|w′|)dy<∞. For the derivative, reproduce u=yF(y) with a fixed Schwartz kernel, differentiate the kernel, apply |w′|≤|u′| a.e., and use the logarithmic weight under convolution. In particular W_S is bounded by 2J, its second derivative is a bounded density, and for D_χ(y)=1+log(q_χ/L)+log(2+|y|),

    ∫ D_χ |W_S″| ≪_F 1+log(q_χ/L)+log(2+S).

No mass proportional to S occurs in these bounds. For comparison ∫W_S=2JS exactly.

**Prime-free sandwich.** Apply the [second-difference sandwich](grh_prime_free_spectral_sampling_second_order_20261211.md) to W_S, at R=c/L. Thus U±=W_S*ρ_R ± |W_S″|*B_R, with support after scaling strictly below the first prime frequency. Since W_S″ is bounded, the real pointwise sandwich error is O_F(L²), by the L¹ masses of K_R and B_R, and the weighted L¹ error is O(L²∫D_χ|W_S″|). The cusp of log|y| at zero therefore also costs O_F(L²) on replacing U± by W_S in the main integral. On the strip of height L/2 the second derivative is bounded by a constant times |W_S″|*D_R with the same D_R as in the earlier sandwich. The functional equation within the primitive χ pairs β and 1−β at each ordinate, so replacing complex evaluations by real ones costs at most O(L²∫D_χ|W_S″|) after normalization, by the same unit-bin count. No ordinate reflection within one character is assumed. One may equivalently evenize each sandwiched test and apply the even explicit formula to the symmetrized spectral measure of χ and its conjugate. The bound on suprema over unit bins follows from weighted L¹ control of the test and its first derivative, so all these sums converge absolutely; analytic tests can first be multiplied by vanishing-type Schwartz cutoffs on the real line and limits taken with the margin below the first prime frequency.

**The gamma and pole corrections.** In scaled y coordinates the main density is one half of Λ_χ+log|y|. The additive correction to obtain the actual gamma density is δ_a(y/L)/2, where δ_a(t)=Re ψ((1/2+a+it)/2)−log|t/2|. The function δ_a is even, integrable, O(t^−2) at infinity and O(1+|log|t||) at zero. For b=(1/2+a)/2,

    ∫_R δ_a(t)dt = 2π(b−1/2).

Indeed up to ±T the integral is four times Im log Γ(b+iT/2)−(T/2)log(T/2)+T/2, with the logarithm real at b. Stirling leaves (b−1/2)π/2 inside that expression. Replace U± by W_S in the gamma defect at cost O_F(L³), then evenize W_S inside the integral. The evenized difference from W_S(0) is O_F(min(y²,1)), uniformly in S. Thus the remaining nonconstant gamma contribution costs O_F(L²) by integrating |δ_a(t)|min(L²t²,1) and multiplying by L. The constant is πL(b−1/2)W_S(0). In the zeta case the two pole terms give πL[U±(iL/2)+U±(−iL/2)]=2πLW_S(0)+O_F(L³), by the strip second derivative bound and the real sandwich error at zero. This yields the stated parity and pole adjustment.

Finally the main integral is JΛS+∫₀^S H_s(F)ds by changing variables and folding even w. Subtraction gives the formula. Positivity of the center integral is used for the ordinary zero-sum sandwich, not to assert positivity of the finite-sample residual.

## Archive retrieval and exact control

- [S61](../../00-navigation/S61.md) needed its higher-order sidecars after the A2/four-code projection. Here the sidecar is the known signed log baseline and the two interval boundaries, not a geometric palette.
- [S183](../../00-navigation/S183.md) distinguishes a terminal-context law from a closed recursive carrier. Here a shared profile yields the boundary identity; reoptimization at each point need not preserve it.
- [S238](../../00-navigation/S238.md) keeps the actual action distinct from its aggregate profile. Analogously real translation before sampling is an explicit operation, not an invariance claim for individually minimized costs.
- Reread directly [Fiorilli–Miller §3.1, Lemma 3.1 and its derivation](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12), cited by the earlier prime-free note: track the conductor, gamma factor, and principal-character pole terms before restricting support. The two-boundary reduction and gamma integral above are additional steps. The comparison does not change their family-density conclusions.

This integer replay exercises the cancellation on 1,500 piecewise-linear cusp controls. The exact mass grows linearly with S; the total variation of the second derivative saturates at 4a. It is a boundary check, not a simulation of zeros.

~~~js
const P=(a,x)=>x<=-a?0:x<=0?(x+a)**2:x<a?2*a*a-(a-x)**2:2*a*a;
const d=(a,x)=>x < -a || x >= a ? 0 : x < 0 ? 1 : -1;
let count=0;
for(let a=1;a<=15;a++) for(let S=1;S<=100;S++) {
 let sum=0,tv=0;
 for(let x=-a;x<S+a;x++){
   const f=x=>P(a,x)-P(a,x-S); // Twice the center-integrated hat.
   const f4mid=P(2*a,2*x+1)-P(2*a,2*x+1-2*S);
   sum+=f(x)+f4mid+f(x+1); // Simpson is exact on each quadratic piece.
   tv+=Math.abs(d(a,x)-d(a,x-S));
 }
 if(sum!==12*S*a*a || tv>4*a || (S>=2*a && tv!==4*a)) throw Error('boundary count');
 count++;
}
console.log(count);
~~~
