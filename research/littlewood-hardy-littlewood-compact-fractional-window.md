# A compact fractional window gives sharper Hardy–Littlewood deficit recovery

The [finite exponential-window test](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) recovers normalized twin-count error from window error ε with a sharp square-root loss. An integrable singularity at the recent edge lets one pay **any fractional derivative order** between zero and one, while keeping a single finite, past-only window and no blind logarithmic frequencies.

Let A(X) count twin-prime starts, V(X)=2C₂∫₂ˣ du/log²u, and f(t)=A(e^t)/V(e^t)−1 away from the initial cutoff. Fix H>0 and 0<β<1. Observe only
```
G(t) = (1/Γ(β)) ∫₀ᴴ exp(−u) u^(β−1) f(t−u) du.
```
This uses the interval [e^(−H)X,X]. Then G(t)→0 is equivalent to the twin-prime main term and hence to the subquadratic [triangle deficit](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md). On a controlled history the count error is **O(ε^(1/(1+β)))**, up to the exponentially damped initial history. In particular β=1/2 gives exponent 2/3 for the count and **4/3** for the normalized squared deficit, plus floor and history terms.

## Positive tail and invertibility

Use convolution on the time line with one-sided kernels, and write g_a(u)=e^(−u)u^(a−1)/Γ(a) for u>0 and zero otherwise. The beta integral gives g_(1−β)∗g_β=g_1. Let K=g_β·1_[0,H], J=g_(1−β)∗G, and T=g_(1−β)∗(g_β·1_(H,∞)). Then (D+1)J=f−R∗f, where R=(D+1)T. For x>H,
```
e^x T(x)= [Γ(β)Γ(1−β)]^−1 ∫_(H/x)^1 (1−v)^(-β) v^(β−1) dv .
```
This is increasing from zero, so R is nonnegative (with no atom at H). Its mass r equals ∫T=∫_H^∞ g_β<1. Thus I−R has causal inverse M=δ₀+R+R∗R+⋯. The same formula gives an exponential moment of R, and for a sufficiently small κ>0, ∫e^(κx)R(dx)<1. The inverse M has that exponential moment as well. In Fourier variables,
```
(1+iω)^β K̂(ω) = 1−R̂(ω).
```
The right side has modulus between 1−r and 1+r at every real frequency. This proves both no blind harmonics and exact order-β derivative loss.

## Recover via short averages, not derivatives of noisy data

Let B_h=h^−1·1_[0,h] for 0<h≤1. The averaged identity is
```
B_h∗f = M ∗ [ B_h∗(D+1)g_(1−β) ] ∗ G .
```
The bracket is a signed integrable kernel. Its derivative part is (g_(1−β)(u)−g_(1−β)(u−h))/h. Because this gamma density is decreasing on the positive half-line and has mass O(h^(1−β)) near zero, its translation difference has L¹ norm O(h^(1−β)); the same estimate holds with e^(κu) weight for sufficiently small κ. For example, split at u=h, where the sign switches, and account for the shift of the exponential weight, which costs O(h). Hence the bracket's weighted L¹ norm is O(h^(−β)). The inverse M has finite weighted norm and costs only a constant.

If the observed |G|≤ε on [t−S,t+1] and |G|≤B on its earlier history, the mean of f in either length-h interval adjacent to t is O(h^(−β)(ε+B e^(−κS))). This follows by applying the unweighted kernel norm on the measured region and its exponential norm to the older tail. Extend f by zero before a fixed initial t₀; later reads are unchanged. For actual twin counts a trivial bound suffices to take B=O(1+t²) (or use the standard upper-bound sieve).

Since A is nondecreasing and log V(e^t) has bounded derivative at late t, the forward mean of 1+f is at least e^(−Ch)(1+f(t)), and its backward mean is at most e^(Ch)(1+f(t)). These bound f(t) by O(h+h^(−β)(ε+B e^(−κS))). Optimize h=(ε+B e^(−κS))^(1/(1+β)) when the error is small. The converse needs only the finite support of K. Choosing S of order log t makes the initial history negligible for the qualitative equivalence.

## Mean-power errors also improve

The same fractional inverse works with the [sliding mean-power observation norm](https://github.com/eliottcassidy2000/abstract-structures/blob/a526f1b0306289c106b22104050e1728c01eea45/abstract-concepts/hardy-littlewood-compact-window-sharp-mean-power-inverse.md). Let 1≤p≤∞ and suppose the discounted L^p norm of G up to t+1 is at most ε (use weight e^(−κ(t+1−s)) on G before taking the norm, with κ>0 sufficiently small). Then
```
|f(t)| ≪ ε^(1/(1+β+1/p)).
```
Replace the box B_h by a smooth nonnegative unit-mass bump supported in [0,h]. With q conjugate to p, the weighted L^q norm of B_h∗(D+1)g_(1−β) is O(h^(−β−1/p)): on u≤2h, estimate the derivative by B'_h∗g_(1−β), whose magnitude is O(h^(−1−β)); for u>2h differentiate the gamma kernel away from zero, giving O(e^(−u)(u^(−1−β)+u^(−β))) up to fixed constants. The undifferentiated part is no larger at scale h≤1. Convolving with M preserves the norm by its weighted mass bound. Hölder controls the short one-sided averages by O(ε h^(−β−1/p)); monotonicity adds O(h), giving the exponent. Cancellation of local L^p mass in every sliding interval of a fixed length also suffices for the qualitative conclusion for p<∞: the discounted norm goes to zero by a geometric sum and the polynomial initial bound. At β=1/2 and p=2, the count error is O(ε^(1/2)) and the normalized deficit is O(ε), up to the floor error.

The mean-power exponent is sharp as well. Use a smooth sign-changing bump f_h of height comparable to h and width h, with zero integral and slope uniformly small, in a late monotone count model. The response is O(h^(1+β)) on an O(h) recent interval. For 2h≤u≤H−2h after the bump, subtract the constant kernel value using its zero integral: the response is O(h³ u^(β−2)), with exponential damping at larger scales. The far endpoint of the compact window gives only O(h²) on another O(h) interval. The total L^p norm is O(h^(1+β+1/p)), including p=1 and p=∞. Taking the model sufficiently late again permits flooring. This separates the derivative order of the chosen observable from the loss due to reading it in mean rather than in sup norm.

## Sharpness for this window

Take synthetic monotone counts V(e^t)(1+c cos(ωt)/ω), with fixed small c>0. They are increasing for sufficiently large t because the derivative of log V(e^t) is bounded away from zero and the oscillation has uniformly small slope. Count error has peaks of amplitude c/ω. The window error is O(ω^(−1−β)), by the multiplier relation. Flooring a late count model changes its normalized values by O(1/V) and does not affect the power barrier. Thus the exponent cannot be improved for this fixed kernel under monotonicity alone. The sharper inverse is purchased by emphasizing the most recent twin count more strongly, not by weakening the arithmetic hypothesis.

## The corresponding prime-sum weight is bounded

The kernel singularity is on the normalized cumulative count, not on individual primes. By Fubini the actual weighted test is a sum over twin starts p≤X with weight
```
W_X(p) = ∫₀^min(H,log(X/p)) e^(−u)u^(β−1)/(Γ(β)V(Xe^(−u))) du
```
minus ∫₀ᴴ K(u)du. Starts below Xe^(−H) all have the same baseline weight; on the recent interval it tapers to zero as (log(X/p))^β/[Γ(β+1)V(X)] as p approaches X. Thus this is an ordinary bounded weighted prime sum with a Hölder endpoint, not a divergent weight on any twin start.

The missing step is still to prove the weighted estimate G(t)→0 for actual twin primes. This is a quantitative equivalent and not a proof of the Hardy–Littlewood main term.
