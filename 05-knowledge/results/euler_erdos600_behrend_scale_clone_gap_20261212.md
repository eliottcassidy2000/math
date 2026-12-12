# A Behrend-scale amplification of the Erdős 600 clone subsequence

[Shannon's marked-triangle cloning recurrence](https://github.com/eliottcassidy2000/math/commit/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d) gives n^(1−ε)-scale infinitely large gaps. Its same exact telescope proves an almost-linear bound with an explicit leading Behrend exponent:

    For every C>2 sqrt(2 log 2), in every residue class mod 3,
    limsup [e(N,3)−e(N,2)]/[N exp(−C sqrt(log N))] = infinity.

Logs are natural. In particular C=12/5 works. The all-order divergence and the ratio question remain open.

## Tune the digit width rather than the observed gap

For a digit dimension k, choose d=2^floor(k/2), M=(2d)^k. The equal squared norm pigeonhole gives a 3-AP-free set S of size at least d^k/(k(d−1)^2+1) in [0,M). In the standard three-part lift, put triangles (x,x+a,x+2a) for 0≤x<M and a∈S, with disjoint parts of sizes M,2M,3M. Matching the edge differences forces a putative extra triangle to come from an arithmetic progression in S, so every edge is on exactly one triangle. Thus E_2(6M)≥3M|S|, where E_2(n)=e(n,2)−1. Appending at most two isolated vertices gives an n_k in any prescribed residue class and yields

    log(n_k² / E_2(n_k)) ≤ k log 2 + 2 log d + O(log k)
                          = 2k log 2 + O(log k),
    log n_k = (log 2)k²/2 + O(k).

Therefore E_2(n_k)/n_k² ≥ exp(−[2 sqrt(2 log 2)+o(1)] sqrt(log n_k)). The coefficient comes from balancing the cost k log 2 for carry-free digits against the cost 2 log d for the squared-norm pigeonhole. With log d asymptotic to βk, the leading cost is (log 2+2β)/sqrt(β), minimized at β=log 2/2.

## Use the tail, not a uniform growth hypothesis

Write g(N)=e(N,3)−e(N,2). The clone argument and the o(N²) theorem give in each residue class

    E_2(n)/(n(n+3)) ≤ ∑_{j≥1} (g(n+3j)−3)/[(n+3j)(n+3j+3)].

If g(N)=O(N exp(−C sqrt(log N))) eventually in that class, the right-hand side is O((1+sqrt(log n)) exp(−C sqrt(log n))): bound it by the integral of exp(−C sqrt(log x))/x, with substitution u=sqrt(log x). Taking n=n_k in that class violates the displayed Behrend lower bound for every C above the threshold. Thus the limsup is infinite, rather than merely at least one. No quantitative version of the triangle removal lemma is required.
