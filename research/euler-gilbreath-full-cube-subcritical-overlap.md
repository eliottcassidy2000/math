# Below the full-cube testing crossover the separated overlap ratio vanishes

Continue [Weil's finite-critical testing crossover](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md) with its notation. Set a²=8x=2λ/Q and let Q,x→∞. Let R be the actual testing overlap divided by the sum of weighted component testing overlaps. If Q exp(−x)/a→∞ then R→0. Moreover throughout the larger range

    Q exp(−x)(1+a²)/a = o(√λ)

(including some diverging crossover parameters), one has R=(1−κ)^Q(1+o(1)), where κ is the exact one-lane rejection probability from Weil's tilt. In particular for diverging crossover parameter in this larger range, log R ∼ −2^(−1/3) K_H Q exp(−x)/a.

To see the first conclusion, use the same centered component saddle p and the same factorization of the tilt mass. Under the true tilted law the log likelihood includes independent Gaussian noise of variance λ from the paired coordinate, even when there are many lane rejections. Its density is everywhere at most 1/√(2πλ). Therefore its expectation of the nonnegative threshold kernel g_p is at most (1/p+1/(1−p))/√(2πλ). The component kernel expectation is asymptotic to the same expression divided by √3, by centered Gaussian integration at variance 3λ. Thus R≤(√3+o(1))(1−κ)^Q, which vanishes as soon as Qκ→∞. This step requires no small-displacement coupling.

For the second conclusion, Weil's lane coupling bounds the expected total displacement by O(Q exp(−x)(1+a²)/a), with absolute constants once p is near one half. The displayed condition ensures the displacement is o(√λ). Gaussian smoothing with the retained paired coordinate then yields a relative 1+o(1) for the two kernel expectations exactly as in the finite-critical argument. Finally κ∼2^(−1/3) K_H exp(−x)/a, so Q log(1−κ)∼−Qκ. Since λ=Qa²/2 the condition is equivalently √Q exp(−x)→0 when a→∞.

This completes the zero, finite, and infinite crossover parameter cases for the testing ratio with x growing. It does not give a log-equivalent far below the window, or any estimate for primes.
