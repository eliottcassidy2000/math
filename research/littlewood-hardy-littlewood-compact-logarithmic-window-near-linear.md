# One compact twin window recovers the count almost linearly

The [compact fractional window](https://github.com/eliottcassidy2000/math/blob/15ea9414a4e68fac3d5980c12add199b0be19e33/research/littlewood-hardy-littlewood-compact-fractional-window.md) gives every fixed positive fractional inverse order. Mixing **all** those orders down to zero gives a genuinely sharper single read. It is still a positive integrable window of finite length, with no point mass, and no blind logarithmic frequencies.

Let f(t)=A(e^t)/V(e^t)−1 be the normalized twin-start discrepancy as before. For any fixed H>0 define
```
k(u) = ∫₀¹ e^(−u) u^(b−1)/Γ(b) db       (u>0)
K(u) = 1_(0,H)(u) k(u)
G = K∗f .
```
Then G(t)→0 iff the twin-prime main term holds, hence iff the Hardy–Littlewood triangle deficit is subquadratic. With sup observation error ε and negligible remote history, the pointwise error is now the sharp **O(ε log(2/ε))**. This improves every fixed fractional power loss.

## A positive causal inverse after truncation

Write g_b for the gamma density in the definition. By elementary Laplace transforms for Re s≥0,
```
k̃(s) = ∫₀¹(1+s)^(−b) db = s / [(1+s) log(1+s)] .
```
Let j(x)=∫₁^∞ e^(−vx) dv/v for x>0 (zero otherwise). Its Laplace transform is log(1+s)/s, since integration in x first gives ∫₁^∞ 1/[v(v+s)]dv. Values at s=0 are understood by continuity. Thus j∗k=g_1(x)=e^(−x) on the positive half-line. Crucially, e^x j(x)=∫₀^∞ e^(−wx)/(1+w)dw is decreasing.

Set J=j∗G and T=j∗(k·1_(H,∞)). For x>H,
```
e^x T(x) = 1 − ∫₀ᴴ e^(x−u)j(x−u) · e^u k(u) du .
```
The integral is decreasing, so R=(D+1)T is nonnegative, supported on [H,∞), with no atom at H (T is continuous there and T(H)=0). Its mass is r=∫T=∫_H^∞k<1. It has an exponential moment since e^x T is monotone and bounded by one. Thus (D+1)J=f−R∗f has the causal inverse M=δ₀+R+R²+⋯ with a small exponential moment. In Fourier variables
```
K̂(ω) = [1−R̂(ω)] / log(1+iω) · iω/(1+iω).
```
In particular |K̂(ω)| is comparable to 1/log(2+|ω|), with the continuous nonzero value at zero. This both excludes blind frequencies and identifies the precise logarithmic loss.

## Recovery

For B_h=h^−1·1_[0,h], the average f is M∗[B_h∗(D+1)j]∗G. The signed kernel in brackets has weighted L¹ norm O(log(2/h)), even with a sufficiently small e^(κu) weight: its derivative part is [j(u)−j(u−h)]/h, and j is decreasing with j(u)=O(1+|log u|) near zero. The difference therefore has L¹ mass O(h log(2/h)); the same decomposition at u=h with the exponential weight adds only O(h). The nonderivative part has bounded norm. Averaging at t and t+h, with |G|≤ε on [t−S,t+1] and earlier bound B, gives short-mean error O((ε+B e^(−κS))log(2/h)). Since A grows monotonically and log V(e^t) has bounded derivative, the one-sided means recover f(t) up to O(h) in addition to that error. Taking h=ε+B e^(−κS) proves the claimed loss with that effective error. For the twin count one can take S of order log t to suppress the initial history.

It is sharp for this kernel even among monotone synthetic counts: perturb the normalized count by c cos(ωt)/ω with c small, as in the fractional case. The observation amplitude is of order 1/(ω log ω), while the discrepancy peaks at c/ω. Late rounding errors can be made negligible. A smooth averaging bump similarly gives an upper bound of order [ε log(2/ε)]^(p/(p+1)) from a discounted L^p observation norm: the differentiated kernel costs O(h^(−1/p)log(2/h)) in the dual norm, by j'(u)=−e^(−u)/u for u>0 and the same local logarithm. This mean-power extension is not needed for the sup sharpness.

## Arithmetic meaning

As with the fixed fractional window, after exchanging sum and integral, each twin start receives a bounded weight. Starts below e^(−H)X share a constant baseline weight, and the recent endpoint of the weight vanishes slowly (on the order of 1/log(1/u) in log-distance u from X). There is no atom at the current count. The gain comes from putting more integrable weight near the latest data, not from proving cancellation for primes. The open estimate is still G(t)→0 for actual twin starts.
