# The switch fraction approaches its limiting curve from below at steep weights

Use [Weil's switch frame](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md). Write n=k+1/2, p=λn, let r_n(p) be the fraction of the current switch atom needed to cancel the weighted raw tail, and set T(λ)=1/λ−1/(e^λ−1). In the Gaussian lane, uniformly as n and λ tend to infinity with no relative growth restriction,

    r_n(λn) − T(λ) = −(1+3η)/(2nλ)
                    + O(1/(nλ²) + 1/(n²λ)).

This proves the negative sign for all λ≥L and n sufficiently large for an absolute constant L. Together with Weil's compact-interval result it removes the upper-end restriction; it does not handle λ tending to zero.

In cell units measured rightwards from the actual switch, put D=n+C/n+O(n^−3), and write W(x)=(1+x/D)^−p. Divide both smooth decline and atomic masses by the current unweighted jump. The initial right density is f(0+)=1−(1+3η)/(2n)+O(n^−2), by the smooth branch formula; on a fixed short interval 0≤x≤1/2 it has derivative O(1/n). For 1/2≤x≤n the same cellwise formula bounds |f(x)−f(0+)| by O((1+x)/n), including crossings of later switches. Beyond n the density stays bounded. Consequently the smooth integral differs from f(0+)∫W by O(1/(nλ²)+exp(−cλ)/n), which is O(1/(nλ²)). Here W≤exp(−cλx) for x≤n, and the exact power tail beyond n is O(2^(-c p)/λ). Since ∫W=D/(p−1)=1/λ+O(1/(nλ²)+1/(n²λ)), this gives the expansion of the smooth part.

For the later atomic sum it is important to subtract the geometric sum *before* bounding. For 1≤j≤n, the j-th switch has x_j=j+O((j+1)/n²) and atom mass m_j=1+O(j/n), uniformly. By the mean-value bound for two exponentials with exponents at least cλj,

    |m_j W(x_j)−e^(−λj)| ≤ C e^(−cλj) [(j/n)+(λ j²/n)].

Indeed |p log(1+x_j/D)−λj|≤Cλ j²/n; this estimate does not require λ j²/n to be small. Beyond n the two tails are O(2^(-c p)) by monotonic comparison with the exact power integral and separated switches. Thus the difference in atomic sums is O((1+λ)e^(−cλ)/n)=O(1/(nλ²)). The resulting difference between r_n and T is the displayed formula. This is the switch frame of the Gaussian model; it is not a prime-data estimate. Compare the [smooth zero at the same steep weights](https://github.com/eliottcassidy2000/math/blob/dff32b3acda068e27719fdac2703a8d5da88fa5c/research/riemann-gilbreath-superlinear-weight-switch-layer.md), which retains both the same atom and the local decline but measures a different offset.
