# A regenerative rare-overflow charge gives the exact price bias

[Euler's intrinsic regenerative criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/9708942336297880391db644a25280a307ace1da/abstract-concepts/gilbreath-intrinsic-regenerative-overflow-criterion.md) sets the crossing threshold at x E O_x→0. When the charge has a nonzero limit, it also gives the exact additional quadratic price coefficient, not just a failure of uniform integrability.

Consider a stationary ±1 gap-sign tape whose cumulative path splits into a base and iid regenerative zero-return residual cycles. Assume finite mean cycle length B and E M²<∞ for ordinary-cycle maximum height M. Let O_x be the unsigned overflow of the single residual cycle clipped to [−x,x] from zero. Assume the base paths, scaled by h on blocks of length floor(Th²), converge weakly to Brownian motion of variance rate v, and their switching payoffs divided by h are uniformly integrable at every fixed positive scaled wall and horizon. If
```
x E O_x → L < ∞,
```
then for the true inverse-price matcher, with F(x) the limiting expected per-site score,
```
F(x)=x−1/2 + [v/4 + L/(2 E B)]/x + o(1/x).
```
Thus the excess convention for the reward per site R(λ)=λ F(1/λ) adds exactly L/(2 E B) to its quadratic coefficient. The dependence between the base and residual does not matter. The conclusion is about regenerative models, not a prime decomposition.

## Fixed diffusive block: rare payoffs add in expectation

Let W_r be the free two-state switching payoff at wall r, and take a length floor(Th²) block. Split the zero-return residual at ordinary-cycle height ηh into low and high cycles. A high cycle is touched with probability o(1) at fixed η,T, from stationary length bias at the left endpoint plus h²P(M≥ηh)=o(1) for new cycles. Call that event E_h. The low residual in the entire block has prefix sup at most 2ηh; the [prefix transport](https://github.com/eliottcassidy2000/math/blob/1242ba26b350bd560e473c8bad2e043f6ae3c7b1/research/gilbreath-overflow-prefix-transport-strictly-weaker-than-hamming.md) absorbs it by shifting the wall by at most a constant times ηh and adding O(ηh).

Outside E_h the high path vanishes. On E_h compare base + high against high alone:
```
W_(r+εh)(high) − W_(εh)(base)
 ≤ W_r(base+high)
 ≤ W_(r−εh)(high) + W_(εh)(base).
```
These inequalities follow by evaluating one sign schedule in the two paths and adding their wall costs; also W_s(−base)=W_s(base). For fixed ε>0 the expected base payoff on E_h divided by h is o(1) by its uniform integrability. Thus after splitting according to E_h, the asymptotic expected base part is its ordinary Brownian expectation; the extra part is squeezed by the high payoffs at neighboring wall prices.

For a fixed c>η, the [stationary local overflow comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/9708942336297880391db644a25280a307ace1da/abstract-concepts/gilbreath-intrinsic-regenerative-overflow-criterion.md) gives
```
E W_(ch)(high)/h = (floor(Th²)/(h E B)) E O_(ch) + o(1)
                 → T L/(c E B).
```
The wall shifts can be sent to zero by continuity in c, first letting h grow at fixed η,ε, then reducing η,ε. At scaled wall c the fixed-block expectation of W_(ch) divided by 2Th therefore tends to the corresponding Brownian block expectation divided by 2T plus L/(2c E B). The Brownian finite-block correction relative to v/(4c) is O_c(1/T).

## Pass to the true infinite expected score

The [sign/deletion comparison](https://github.com/eliottcassidy2000/math/blob/33ad6dbce512447388c04e0b0824fcb5b17daa0b/research/gilbreath-growing-wheel-saturation-exact-coefficient.md) sandwiches the true excess above x−1/2 by half the switching payoff per site at walls x+O(1), with a boundary error O((x+1)/N) on length N. The O(1) wall shifts disappear by the same neighboring-price squeeze. At each fixed x one may compare its infinite expected optimum with expected optima on blocks of length floor(Th²), using free initial phase: joining costs at most O(x+1) per block, so stationarity gives normalized error O(1/T) at x=ch after multiplying by h. Existence of the infinite expected value follows from these same subadditive/superadditive bounds on bounded seam errors. Now let T→∞ and take c=1. This proves the stated coefficient.

There is a parallel with [Chowla prefix energy](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md), where the rare selected contribution has to be estimated at its own scale rather than inferred from a weak limit; [the K44 seam read](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) separates a mixed term before gluing; and [the prime named-gap budget](https://github.com/eliottcassidy2000/math/blob/ca925c043cd1bedef5f4f22697191e0ab2cfd6f4/research/gilbreath-first-crossings-budget-named-medium-gaps.md) charges local crossing costs without pooling incompatible paths. No arithmetic regeneration or prime moment estimate follows from those analogies.
