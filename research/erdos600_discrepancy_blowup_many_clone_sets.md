# The Erdős #600 discrepancy bonus has many exact-size witnesses

Fix b and a compact interval of interior dilation factors 1<t<2. Let G be an extremal b-capped graph on m vertices, with e=F_b(m), average degree d, and let k=(t−1)m be integral. Cloning any k-subset gives a graph on tm vertices with cap 2b. For each fixed 0<η<1/6, a fraction at least
```
exp(−O(m^(1−2η)))
```
of the exact-size k-subsets give at least
```
t²e + Ω(m^(1−2η) d^(1/3)) = t²e + m^(4/3−2η−o(1))
```
edges. At η=0 the same method gives exponentially many exact-size clone sets with the full order m d^(1/3) bonus (the fraction estimate alone is not useful at that endpoint, but the direct counting argument below is). This is a multiplicity statement for named clone sets, not a count of nonisomorphic outputs and not an eventual Erdős #600 gap.

## Bias the clone probabilities, then condition on the exact count

Write p=t−1 and choose a positive-discrepancy set S, with s=|S|/m and y_i=1_S(i)−s. Use [Janzer–Tomon–Yip, Theorem 1.2](https://arxiv.org/html/2609.37961v2) for disc⁺(G)≫m d^(1/3): d=o(m) by triangle removal for fixed b, while d=m^(1−o(1)) by the one-page lower bound. Assign independent Bernoulli clone indicators X_i with probabilities p_i=p+ελ y_i. Here λ=c m^(−η) for a sufficiently small dilation-dependent c and ε∈{±1} makes the linear degree term nonnegative. The probabilities stay uniformly away from 0 and 1, and their sum is k.

By the exact [centered discrepancy calculation](https://github.com/eliottcassidy2000/math/blob/be646a5ef57db679ec82a7ccd125dba02025731f/research/erdos600_partial_blowup_positive_discrepancy_superlinear_correction_20261214.md), the expected edge score Σ_(ij∈E)(1+X_i)(1+X_j) beats t²e by Ω(λ² m d^(1/3)). More explicitly, choose ε to match the sign of Δ=Σ_(i∈S)d_i−2es. The excess is εtλΔ+λ²(e(S)−s²e−sΔ)≥λ²(e(S)−s²e), since t≥λ. The latter is at least λ²[disc⁺(G)−e/(4(m−1))].

Condition now on ΣX_i=k. Uniformly for deletion of at most two Bernoulli coordinates, the probability that the remaining sum takes an integer value at bounded distance from its mean is 1/√(2πσ²)·(1+O(1/m)), where σ² is its variance. For completeness, Fourier inversion on |u|≤m^(−2/5) expands the centered characteristic function as e^(−σ²u²/2) times 1 plus the imaginary odd cubic and remainder O(m u^4+m²u^6). The bounded target offset introduces an imaginary odd linear term; the remaining error is O(u²+m u^4+m²u^6) after integration of the odd terms. The tails are exponentially small since all probabilities are bounded away from 0,1. Integrating gives absolute error O(m^(−3/2)), uniformly. Deleting two coordinates changes σ² by O(1).

Thus each one-site or two-site inclusion probability after conditioning is its original value times 1+O(1/m). Edge score changes in expectation by O(e/m)=O(m), while λ² m d^(1/3)=m^(4/3−2η−o(1))≫m. The conditional expectation consequently beats the baseline by at least twice a suitably chosen G_0≍λ² m d^(1/3). Since every score is O(m²), the conditional probability of beating it by G_0 is at least Ω(G_0/m²), inverse-polynomial in m. Every resulting graph retains all original triangle witnesses and each can supply at most two copies, so the triangle cap is satisfied automatically.

## Transfer mass into a count of clone sets

Let P denote the unconditioned tilted product law and U the independent p-product law. The latter becomes uniform on k-subsets after conditioning. Under P the log likelihood log(dP/dU) has mean O(mλ²) by the Bernoulli relative entropy Taylor bound. Its independent summands have ranges O(λ). Hoeffding therefore gives probability exp(−Ω(mλ²)) of exceeding a sufficiently large constant times mλ². Conditioning on the count costs only a factor O(√m) by the local estimate. The conditional likelihood ratio differs from the unconditioned one by a factor bounded above and below, since both probabilities of the exact count are Θ(m^(−1/2)).

Thus all but a negligible portion of the inverse-polynomial success mass has conditional likelihood at most exp(O(mλ²)). Under the uniform k-subset law the success probability is at least an inverse polynomial times exp(−O(mλ²)), which is the stated bound. For η=0 use instead the largest tilted conditional atom: all Bernoulli parameters stay bounded away from 0,1, so no atom has mass more than O(√m)(1−c_0)^m. The inverse-polynomial success mass then directly proves exponential multiplicity at the full bonus scale.

## Structural comparisons

The [positive discrepancy blowup](https://github.com/eliottcassidy2000/math/blob/be646a5ef57db679ec82a7ccd125dba02025731f/research/erdos600_partial_blowup_positive_discrepancy_superlinear_correction_20261214.md) moves one fractional witness into an exact graph; the product tilt and local limit retain a large set of such witnesses. [Dyadic Gram gluing](https://github.com/eliottcassidy2000/math/blob/6c648841fecabceaf54c4639dc56de002dfff7de/05-knowledge/results/shannon_dyadic_gram_exact_prolongation_two_hidden_digits_20261212.md) separates a quadratic read from its exact marked constraints, here the score and the integer clone count. [The Chan–Pak slide entropy](https://github.com/eliottcassidy2000/math/blob/b4fe1a1cfa78e6a00795dfd97dbb56629bed28f6/05-knowledge/results/chanpak_reservoir_slide_20261115/SLIDE_ENTROPY.md) motivates pricing the named realizations rather than inferring multiplicity from one existence witness.
