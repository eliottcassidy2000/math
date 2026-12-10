# The totient records form a marked Poisson process, also under prime-odds tilt

The [canonical record clock](https://github.com/eliottcassidy2000/math/commit/13b34524a907e3cd645db0097f4aa7d78ab5ce11) and Euler's Fréchet maximum at the original odds can be extended to the whole record process. It retains the accumulated radical at each extreme, and connects to the [prime-odds tilt already used for rational slopes](https://github.com/eliottcassidy2000/math/commit/a124d14e2e1d9b1ddbc0f9210f497de60b15a62a).

Fix \(\theta>0\), selecting primes independently with probability \(\theta/(p-1+\theta)\). Retain \(Q_i,R_i,U_i=\log(1/R_i)/\log Q_i\) as in the preceding canonical-prefix note, and mark \(D_i=\log Q_i/\log p_i\). Define \(\pi_\theta\) as the law of \(D=1+X\) with \(X\) the generalized [Dickman perpetuity](https://arxiv.org/abs/1706.08192) of parameter \(\theta\). On time \(s\in[0,1]\), height \(y>0\) bounded away from zero locally, and mark \(d\ge1\),
\[
 \sum_{i\le N}\delta_{(i/N,\ U_i/N^{1/\theta},\ D_i)}
 \ \Longrightarrow\
 \operatorname{PPP}\left(ds\,\theta y^{-1-\theta}dy\,d^{-\theta}\pi_\theta(dd)\right).
\]
The global maximum thus has limiting CDF \(\exp[-\kappa_\theta x^{-\theta}]\) at \(x>0\), where
\[
                   \kappa_\theta=\frac{e^{-\gamma\theta}}{\Gamma(1+\theta)}.
\]
Its limiting location is uniform; the associated radical mark is independent of that location and of the maximum size, with law \(d^{-\theta}\pi_\theta(dd)/\kappa_\theta\). In particular at \(\theta=1\) the winning mark has density \(\rho(d-1)/d\), for Dickman's function \(\rho\), and mean \(e^\gamma\) instead of the unconditioned mean \(2\).

## Transfer from exact prime clocks to the stationary model

The tilted no-selection hazard is
\[
 A_\theta(x)=\sum_{p\le x}\log(1+\theta/(p-1))
             =\theta\log\log x+C_\theta+o(1).
\]
Couple the next selected prime with an independent exponential \(E_i\) as before. Lattice overshoots are summable almost surely by the same expectation over selected primes. Consequently
\(\log\log p_i=c+\theta^{-1}\sum_{j<i}E_j+u_i\) with \(u_i\) convergent almost surely. The unit-clock tail comparison in the earlier proof applies without change to fixed \(\theta\), giving \(\log\log(1/R_i)=\log\log p_{i+1}+o(1)\). Extend the exponential sequence independently to negative indices and define
\[
 D_i^* = 1+\sum_{j<i}\exp[-(E_j+\cdots+E_{i-1})/\theta].
\]
For late indices in the sum defining the actual \(D_i\), the factors \(\exp(u_j-u_i)\) are uniformly close to 1. Finitely many early indices, and the extra negative-index tail of \(D_i^*\), have contributions tending to zero. Hence
\[
             D_i/D_i^*\to1,\qquad U_i/(e^{E_i/\theta}/D_i^*)\to1
             \quad\text{almost surely}.
\]
The stationary ergodic \(D_i^*\) has law \(\pi_\theta\).

## Future dependence does not change the Poisson intensity

For a nonnegative continuous test \(f\) compactly supported away from \(y=0\), let \(Y_i^*=e^{E_i/\theta}/(N^{1/\theta}D_i^*)\). Conditional on the past,
\[
 p_{i,N}=\mathbb E[1-e^{-f(i/N,Y_i^*,D_i^*)}\mid\mathcal F_{i-1}]
 =\frac1{N(D_i^*)^\theta}
     \int_0^\infty(1-e^{-f(i/N,y,D_i^*)})\theta y^{-1-\theta}\,dy
\]
for large \(N\), since the support is above the conditional lower edge. In particular \(0\le p_{i,N}\le C_f/N\). The product
\[
    M_N=\prod_{i\le N}\frac{e^{-f(i/N,Y_i^*,D_i^*)}}{1-p_{i,N}}
\]
is a mean-one exponential martingale at its terminal time and is bounded by a deterministic constant. The ergodic theorem, first on each fixed time subinterval and then with a mesh approximation in \(i/N\), gives convergence of \(\sum_i p_{i,N}\) to the integral of \(1-e^{-f}\) against the claimed intensity. Since \(\sum_i p_{i,N}^2=o(1)\), the compensator product tends to its Laplace-functional constant. Multiplying by the bounded \(M_N\) and taking expectations gives the Poisson Laplace functional. This uses predictable probabilities, not independence of neighboring extremes.

The almost-sure relative comparisons transfer the point-process statement to the actual addresses: finitely many early indices scale away, the expected stationary count above any fixed positive \(y\)-threshold is bounded, and continuous tests supported in a compact mark range have uniformly small change under a sufficiently small relative perturbation. Mark and height tails for the largest point are also tight by the conditional Pareto bound and integrability of \(D^{-\theta}\). The process has a unique maximum almost surely, giving its stated location and mark laws.

## The Euler constant and the mark tilt

The stationary recursion is \(D_{i+1}^*=1+e^{-E_i/\theta}D_i^*\). Thus for \(0\le x\le1\), \(\Pr(D-1\le x)=x^\theta\mathbb E[D^{-\theta}]\). Independently the past exponentials give \(D-1=\sum_t e^{-t}\) over a rate-\(\theta\) Poisson process on positive \(t\). Its [scale-invariant Poisson Laplace transform](https://wrap.warwick.ac.uk/id/eprint/125103/7/WRAP-Dickman-subordinator-renewal-theorems-disordered-systems-Zygouras-2019.pdf#page=2) is
\[
   \exp\!\left[-\theta\int_0^u(1-e^{-s})\,ds/s\right]
       \sim e^{-\gamma\theta}u^{-\theta}.
\]
Computing the same leading Laplace term from the exact distribution on \([0,1]\) gives \(\Gamma(1+\theta)\mathbb E[D^{-\theta}]u^{-\theta}\), proving the constant. This retains an explicit dependence between geometry and extreme likelihood through the tilt \(d^{-\theta}\), not just an unmarked maximum. It remains a result on typical canonical prefixes and does not settle exceptional derivatives in Erdős #50.
