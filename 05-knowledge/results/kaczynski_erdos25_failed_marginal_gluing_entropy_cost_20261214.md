# Entropy cost of the paired-prime bracketing obstruction

[Gauss's paired-prime board](https://github.com/eliottcassidy2000/math/blob/bce5eca3e73e43a9ef12134e0dc2c163ff14988e/research/gauss_erdos25_marginal_rectangle_bracketing_barrier_20261214.md) defeats finite outer rectangle brackets even with exact bank marginals, but its bad couplings have to pay growing relative entropy. The precise order of this cost for a fixed macroscopic false hit probability is log P when all correlated pairs lie past prime P. This makes one quantitative distinction between paying for activation and merely tracking finitely many marginal reads.

Let μ be product Haar, pair successive primes p_i<q_i as in Gauss, and let U_P be the union of paired hits with p_i≥P. Then μ(U_P)≤Σ_{n≥P}1/n²=O(1/P). For any probability ν with ν(U_P)≥η>0, data processing onto the event U_P gives

    D(ν || μ) ≥ η log(1/μ(U_P)) − log 2 ≥ η log P − O(1).

Indeed the two-point relative entropy contains ν(U_P) log(1/μ(U_P)), the other cross-entropy term is nonnegative, and the binary entropy loss is at most log 2. The inequality holds without even assuming exact marginals.

The order is attainable for every fixed η<1 **with both marginals exactly Haar and changes to only a finite late block**. Fix A>1 large enough, take the successive pairs between P and P^A, and use Gauss's common-uniform coupling independently across these pairs. Mertens' prime reciprocal theorem and the telescoping interleaved difference give Σ 1/q_i → (log A)/2; choosing A large enough ensures the probability of some paired hit exceeds η. For one pair put α=1/p_i≥β=1/q_i. Its new bit masses are (β,α−β,0,1−α), with the old Bernoulli marginals. Its relative entropy against the independent bit masses is at most

    β log(1/α) + (1−α)log(1/(1−β)) ≤ β(log p_i+2).

The omitted term (α−β)log((α−β)/(α(1−β))) is nonpositive. Conditional on those bits the higher prime digits are unchanged, so the bit entropy is the full pair cost. Add over independent pairs and use log p_i≤A log P and Σβ=O_A(1). This yields the claimed O_η(log P) upper bound. It also keeps rectangle convergence because every changed coordinate escapes past P.

## What additional control would actually kill this comparison obstruction

If ν_t converges to μ on fixed rectangles and D(ν_t||μ) stays bounded, then ν_t converges on **every fixed μ-measurable board**. Approximate its indicator in μ-measure by a finite union from the rectangle algebra (the factors may be cylinders). On the symmetric difference E, data processing gives ν_t(E)≤(D+log 2)/log(1/μ(E)), uniformly in t. Let the approximation error tend to zero after using convergence on the bracket surrogate. This uses approximation in measure, not impossible measure-one outer brackets.

For the actual integer problem this is a sufficient comparison-measure condition only. Empirical measures placed at full profinite integer points are singular, so that entropy bound is not automatic; a proof must supply genuine smoothing or a finite projection that still controls the activated remainder. The paired-prime board itself already has small arithmetic density by its summable reciprocal moduli. No example of an arithmetic density failure, and no proof of unrestricted Erdős #25, is claimed.
