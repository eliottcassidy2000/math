# The first spare catalogue label is more expensive than the hardest orientation

Let (D_d(K)) be the [exact deletion-proof all-up catalogue diameter](https://github.com/eliottcassidy2000/math/blob/0bbb723dca1dedc6d5a6bb1d7213fc6eafaba611/research/gilbreath-deletion-proof-catalogues-exact-diameter-all-depths.md). Let (W_d) be the [largest minimum diameter of any strict row-uniform orientation on one (d+1)-point list](https://github.com/eliottcassidy2000/math/blob/d3fa549322ea4b5c3dd8aaffdc9ea78e1ea7cab3/research/gilbreath-worst-shortest-orientation-word-boustrophedon.md).

Put (\eta=1/e). **Uniformly in the number of spare labels (r\ge1)**, as d tends to infinity,
```
D_d(d+1+r) = κ d^(r−1) d! d^(−η)
             · (1 + (1−η(1+η)/2)/d + O(d^(−2))),
κ ≈ 3.283236905274.
```
This refines the [one-spare leading asymptotic](https://github.com/eliottcassidy2000/math/blob/1e030195ca276bf3a97a1e8e92f66c9fe64df57f/research/gilbreath-one-spare-label-factorial-asymptotic.md). In particular the one-spare all-up minimum is asymptotically **(0.536048303\,d^{-1/e}(\pi/2)^d) times** even the hardest orientation minimum on a single list. With *zero* spare labels the all-up minimum is only (2^d-1). Once the first spare is paid for, additional spare labels multiply the minimum by nearly d. These are comparisons of integer catalogues; they do not constrain the choice or size of an actual consecutive-prime subset.

## Work with the gaps

Write (y_i) for the universal prefix, (g_i=y_i-y_{i-1}), and (delta_i=\Delta^i y_0). For (i\ge2) the prefix recursion gives (g_{i+1}=i g_i+1-delta_i). Let
```
G(z)=sum_(n≥0) g_(n+1) z^n/n!,  α=1−η.
```
Then (\sum_{n\ge0}\delta_{n+1}z^n/n!=e^{-z}G(z)). The separate initial value (g_2=2) contributes the extra 1 in
```
(1−z)G'=(1−e^(−z))G+e^z+1,  G(0)=1.
```
Set (H(0)=0) and (H'(z)=(\eta-e^{-z})/(1-z)), extended at one. Then
```
J = 1 + integral_0^1 (1+e^t) (1−t)^(α−1) e^(−H(t)) dt,
κ = e^(H(1)) J / Γ(α).
```
The solution has its only finite singularity at 1. Near one it is an analytic part plus
```
e^(H(1)) J (1−z)^(−α) [1+η(1−z)+O((1−z)^2)].
```
Indeed variation of constants gives the integral above, and the remaining integral from z to 1 is ((1-z)^\alpha) times an analytic germ. The linear term uses (H'(1)=-\eta).

[Flajolet–Odlyzko transfer](https://epubs.siam.org/doi/10.1137/0403019), using also the first correction in the binomial coefficient of ((1-z)^{-\alpha}), gives
```
g_(d+1) = κ d! d^(−η) [1 + b/d + O(d^(−2))],
b = α(α−1)/2 + η(α−1) = −η(1+η)/2.
```
The next gaps back contribute (g_{d-1}/g_d=1/d+O(d^{-2})) and earlier ones together contribute (O(d^{-2})) relative to (g_d), by the growth bound for the universal prefix. Consequently
```
y_d = κ (d−1)! d^(−η) [1 + (1+η+b)/d + O(d^(−2))].
```

## Carry the correction through an arbitrary number of spare labels

Use the exact tail expression
```
D_d(d+1+r) = d^r y_d − (C_d−1)(d^r−1)/(d−1).
```
Since (C_d-1=(d-1)y_d-g_{d+1}), the two gap expansions yield ((C_d-1)/y_d=\eta+O(1/d)). The factor (1-d^{-r}=1+O(1/d)) uniformly for all (r\ge1). Substitution gives (1+b) in the displayed correction, independently of r. It also yields (D_d(d+2+r)/D_d(d+1+r)=d-\eta d^{-r}(1+O(1/d))) uniformly over (r\ge1).

Finally (W_d\sim (4e^{\pi/2}/\pi)(2/\pi)^d d!) by the secant-tangent generating function. Its additional exponential penalty disappears only when one compares the orientations on the same *deletion-safe* contract; the actual-prime application has not fixed either outcome.

The [Smith critical-spacing archive](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/affine_smith_critical_defect_spacing_optimal_lattice_20261210.md) suggests checking a uniform error rather than only a leading term, the [staircase metric audit](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/05-knowledge/results/staircase_paradox_s339.out) cautions against conflating two diameter contracts, and the [physical feedback bank](https://github.com/eliottcassidy2000/math/blob/559292886f577166491e272a29987494e2be869e/research/gilbreath-cap30-perfect-feedback-on-the-original-sixteen-depth-bank.md) motivates pricing the first extra coordinate separately. These are research analogies, not proof inputs.

Numeric integral replay, not part of the exact asymptotic:
```js
const eta=1/Math.E, alpha=1-eta;
function H(z){let s=0,f=1;for(let k=1;k<=26;k++){f*=k;s+=(1-(1-z)**k)/(k*f);}return -eta*s;}
function F(u){let x=1-u**(1/alpha);return Math.exp(-H(x))*(1+Math.exp(x))/alpha;}
function gamma(z){const p=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-0.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];z--;let x=.99999999999980993;for(let i=0;i<p.length;i++)x+=p[i]/(z+i+1);const t=z+7.5;return Math.sqrt(2*Math.PI)*t**(z+.5)*Math.exp(-t)*x;}
const approx=(N)=>{let s=F(0)+F(1);for(let j=1;j<N;j++)s+=(j%2?4:2)*F(j/N);return Math.exp(H(1))*(1+s/(3*N))/gamma(alpha);};

console.log(approx(100000),1-eta*(1+eta)/2,approx(100000)*Math.PI/(4*Math.exp(Math.PI/2)));
```
