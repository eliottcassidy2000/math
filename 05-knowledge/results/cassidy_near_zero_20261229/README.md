# Near-zero phases and the Latin squares on 53 branches

**OPEN.** The full 160th-moment bound and Hardy's pointwise circle conjecture remain unresolved. On the graph side the proposed simultaneous 2,968 Latin squares are impossible. This eliminates the equality case for a distance between two completions. The existence of one degree-57 Moore graph remains open.

## The cancellation obtained

Let $r_2(m)$ count signed ordered integer representations of $m$ by two squares. Use the [same disk on both sides](../cassidy_same_shells_20261229/README.md), $R$ the physical radius and $M$ a dyadic band of squared norms. For ordered tuples of 160 labels of size comparable to $M$, use product weights from $\phi(m/M)r_2(m)m^{-3/4}$ and let
$$
 \Delta=\sum_{i=1}^{80}\sqrt{m_i}-\sum_{i=81}^{160}\sqrt{m_i}.
$$
Keep only tuples with no nonempty subset having square product. Let $\lambda=C$ be [Cassidy's calibrated constant](../cassidy_tournament_20261229/ANGLE.md).

1. [One thin interval](TENT.md). A deficit in the positive weighted gap count relative to a smooth reference is enough to test the moment. The fine count sees only $1/8<R|\Delta|<\lambda^2/8$. The inverse has positive coefficients, which makes a one-sided inequality sufficient.
2. [Fourteen counts with no reference density](FOURTEEN.md). Thirteen dilation factors eliminate the density comparison. Take one signed combination of fourteen nonnegative counts on adjacent scales. Only gaps with $1/8<R|\Delta|<\lambda^{15}/8$ enter. The full span is less than $0.74\%$ of its left endpoint. Upper limits on the band sum are retained in this version. The [concurrent autocorrelation comparison](../../../research/torus-hardy-autocorrelation.md) removes that extra parameter with wider gap support.
3. [Quantitative cancellation](EXPANSION.md). Averaging all fourteen widths together over one more factor $\lambda$ gives a thirteen-term expansion. All thirteen terms cancel exactly. At $R=M^{41/40}$, where the [older coefficient perturbation](../cassidy_concentration_20261229/FOURIER.md) planted a peak, the individual counts normalized by $\sqrt M$ have order $M^{1559/40}$. Their signed combination is $O_\epsilon(M^{77/40+\epsilon})$. Its error uses the earlier sixth moment and arithmetic band bound. This comparison does not improve the pointwise circle exponent.
4. [Stronger restrictions on the surviving labels](PRIVATE.md). The moment test and fourteen-count test remain equivalent after requiring all label separations to exceed $\sqrt M$. In every nonempty subset, some label must have a product greater than $\sqrt M$ of prime factors that occur there exactly once and nowhere else in the subset. These primes split in the Gaussian integers. This improves the [earlier threshold](../../../research/torus-hardy-prime-factors.md#the-order-160-improvement) by using two slots together in the Fourier integral.

The required bound for the signed sum over the unresolved bands is $O(R^{2\delta})$ with $\delta=1-\rho\approx0.00306086$. For comparison, at the displayed scale this is $M^{0.00627\ldots}$, far below the proven error exponent $77/40=1.925$. Even a full estimate at this order would give the pointwise exponent $1/4+(1+2\delta)/320$ in squared radius, up to arbitrarily small losses. [An unbounded sequence of moment orders](../cassidy_concentration_20261229/MIXED.md) would suffice for Hardy.

Two additional ways of locating the missing cancellation use different expansions.

* [Separated pairs](PHASE.md) reduces the question up to arbitrarily small power losses to eighty separated pairs, with one integer uniquely recoverable in any pair after its difference and the other pairs are specified. Poisson summation there removes the zero mode and exposes a quadratic phase. Its amplitude still depends on the arithmetic near that phase.
* [Rational frequencies](ARITH.md) uses the divisor identity and [Bloom and Maynard's rational energy bound](https://arxiv.org/pdf/2011.13266#page=2). After this transformation all reduced total frequencies of denominator at most $R^{4/3}M^{79/3}$ fit in the budget, with absolute values taken after integration. Large denominators remain. This is a separate representation of the moment, without a termwise identification with the fourteen counts.

## Two distinct roles of the angle

The analytic calculation uses $C$ as a scale ratio. Other fixed ratios between 1 and 2 also work. Making the ratio close to one narrows the intervals and enlarges the inverse constants. On the graph side the angle $\theta=2\pi r/(80C)$ has $r=\cos\theta=49846957/50000000$. Its rational denominator lets exact cosine sums distinguish integer histograms.

* [Opposite ends of a changed edge](LATIN.md). Two distinct completions fixing the erased matchings and exterior incidence must replace at least **8,160** old edges. A row that loses five neighbors and gains five forces an order-five Latin square. At a changed edge the other endpoint then needs at least six changes. The simultaneous 2,968 squares required for the earlier 7,420 equality are therefore impossible, regardless of the angle.
* [Separating the possible neighborhoods](COLORS.md). For a fixed completion there exists a placement of the three-dimensional ball labels detecting every five-neighbor exchange in a chart. Four placements suffice to separate every candidate neighborhood for a given site with only the chart fixed. Three random templates detect changes from one reference completion simultaneously across all charts at all roots with probability greater than $96.37\%$. These are existence and probability results for chosen exact observations. The graph does not supply a canonical labeling.

## Reproduction

The scripts are standard-library Python. They test the exact angle and signed moment cancellations, the 39,950 endpoint cases and boundary inequalities for the distance bound, and the rational probability bounds. They do not enumerate Moore completions or simulate an asymptotic proof.

```sh
python3 -B tent.py | diff -u tent.out -
python3 -B checklatin.py | diff -u checklatin.out -
python3 -B colors.py | diff -u colors.out -
```

The [angle and moment arithmetic](tent.out), [distance certificate](checklatin.out) and [histogram arithmetic](colors.out) are recorded next to the proofs.
