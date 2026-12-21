# The critical gasket root-loop transition has a logarithmic delay

The [strict tilted transition](https://github.com/eliottcassidy2000/math/blob/c80b4326c122ddf53f5e32dc8aed0ff02684b1a7/research/heraclitus-sierpinski-double-dimer-root-fugacity-bottleneck.md) left the equality case open. At z=1+π²/(2k²), the equal-mask root-loop probability tends to 1/2, with deficit asymptotic to 3/(4 log k). The first displacement of the transition is π² log(k)/k³ in z.

More precisely, for z=1+π²/(2k²)+c log(k)/k³ and fixed c<π²,
```
(1/2−p_k) log k → 3/[4(1−c/π²)].
```
For c>π², p_k→0. Inside the centered window z=1+π²/(2k²)+(π² log k+b)/k³, with fixed b, the limit is 1/[1+(1+y_b)^3], where y_b is the unique positive solution of
```
H(y_b) = b/π² − 1 − log(2/π) − 1/4.
```
The clock H is defined below without an arbitrary additive constant. At b=0 the limit is about 0.0678715.

## A corrected discrete step clock

Put a²=(z−1)/2, f_a(u)=u²+a²/(1+u/2), F_a(u)=u+f_a(u). The exact recurrence is y_(j+1)=F_a(y_j), y_0=0, and p_k=z/[z+(1+y_(k−1))^3]. For a>0 set
```
G_a(y)=∫₀ʸ du/f_a(u) + (1/2)log(f_a(y)/f_a(0)).
```
On each fixed bounded nonnegative interval, f_a is comparable to u²+a², f_a′=O(u+a²), and f_a″=O(1), uniformly as a→0. The integral across one step is 1−f_a′(u)/2+O(f_a(u)): expand f_a(u+t) for 0≤t≤f_a(u) and use (f_a′)^2=O(f_a). The logarithm adds f_a′(u)/2+O(f_a(u)). Thus E_a(u):=G_a(F_a(u))−G_a(u)−1 is O(f_a(u)); along a run the absolute errors sum to O(y) up to height y because f_a(u) is the step length.

Uniformly for y in a compact positive interval,
```
G_a(y)=π/(2a) − log a + 1/4 − 1/y + log y + o(1).
```
For the integral subtract 1/(u²+a²), scale u=a v, and use dominated convergence: the scaled difference converges to v/[2(1+v²)^2], with a constant multiple of v/(1+v²)^2 as majorant on the bounded original interval. Its integral on [0,∞) is 1/4. The unperturbed integral is arctan(y/a)/a. The same expansion holds at y comparable to 1/log k for a comparable to 1/k: the arctangent error is O(a²/y³), the logarithm has o(1) error, and y/a→∞ in the rescaled integral.

First passage through a target y is G_a(y)+O(1) on bounded intervals. Indeed the accumulated step errors stay bounded, the overshoot lies within the preceding full step, and G_a has uniformly bounded variation across one step there (or use positivity of G_a′=(1+f_a′/2)/f_a). Since π/(2a)=k−(c/π²)log k+o(1), bracket the passage by targets t/log k with t just below and above 1/(1−c/π²). This proves the claimed scaled height and hence the probability deficit. For c>π² passage through any fixed small positive target occurs (c/π²−1)log k+O(1) steps before k; then y↦y+y² supplies a diverging lower bound.

## The bounded centered window

At a=0 put g(y)=−1/y+log y and write x_m=F_0^(−m)(y). Direct algebra gives
```
g(F_0(x))−g(x)−1 = log(1+x)−x/(1+x) = E_0(x),
H(y)=lim_m [g(x_m)+m] = g(y)−Σ_(m≥1) E_0(x_m).
```
Since 1/x_m−1/x_(m−1)=1/(1+x_m), x_m=O(1/m) locally uniformly in y, and the terms are O(x_m²). The derivative ratio is
```
g′(F_0(x)) F_0′(x) / g′(x) = 1+[x/(1+x)]³.
```
Consequently the derivatives of the defining approximants converge locally uniformly to g′ times a strictly positive product of reciprocal ratios. H is strictly increasing, and H(F_0(y))=H(y)+1 implies full range, by repeated forward and inverse iteration.

For fixed b, π/(2a)−log a=k−b/π²+log(2/π)+o(1). The first-passage estimate at small fixed δ is k−1/δ+log δ+O_b(1), so choose δ small enough to pass it by k−1, but only a bounded number of steps earlier. The one-step overshoot is bounded, as are the subsequent bounded number of iterates, keeping y_(k−1) in a compact positive interval. Along any convergent subsequence with limit y, the last M preimages converge to x_m; this follows from strict monotonicity and uniform convergence of F_a on bounded nonnegative intervals. Their clock errors converge to Σ_(m≤M) E_0(x_m); earlier errors sum in absolute value to O(x_M) in the limit. Sending M to infinity gives
```
k−1 = π/(2a)−log a + 1/4 + H(y) + o(1).
```
The unique possible limit is therefore y_b, with the −1 due to the root being at index k−1.

Numerical replay uses the exact drift with z−1 evaluated directly, not by subtracting rounded z from 1. At k=8,000,000, b=0 in the centered window gives 0.06787494; c=0 on the leading threshold gives 0.44850589, consistent with the slow logarithmic deficit. This is only the tilted boundary law on the Sierpiński gasket, not a fixed-count asymptotic or a cubic-lattice bound.
