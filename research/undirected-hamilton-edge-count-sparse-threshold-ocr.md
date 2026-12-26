# Undirected Hamilton path edge-count OCR has a sharp sparse threshold at p~n^(-1/2)

Extends the [fair-edge marginal sufficiency theorem](https://github.com/eliottcassidy2000/each-problem/commit/b1b0423a582972c817269b9f1d2d8a57e4c275d8). **Proved for arbitrary edge probability sequence 0<p_n<1.** Let H count oriented Hamilton path orderings in G(n,p), let h=n!p^(n−1), and let R_n=Var(E[H/h | total edge count])/Var(H/h). Put theta=(1−p)/p. Then

    theta/sqrt(n) → 0       => R_n → 1;
    theta/sqrt(n) → c∈(0,∞) => R_n → exp(−2c²);
    theta/sqrt(n) → ∞       => R_n → 0.

In particular p~a/sqrt(n) gives the nontrivial crossover exp(−2/a²). Edge-count sufficiency fails in sparse graphs, despite its exact asymptotic success at p=1/2. The phase transition is about ensemble mean-square prediction, not existence of Hamilton paths.

## Exact coefficient bank

Use independent normalized centered Bernoulli coordinates Y_e=(1_e−p)/sqrt(p(1−p)); then 1_e/p=1+sqrt(theta)Y_e. The likelihood expansion is multilinear. Given a fixed first undirected Hamilton ordering, denote by A the number of adjacent selected positions in a uniformly chosen k-subset of its n−1 edges. Such a subset has k−A path runs. Collapsing each run gives its inclusion probability 2^(k−A)/(n)_k in a uniform second ordering, so the kth total Walsh energy relative to theta^k is
    T_k = (2^k/k!)(n−k)/n · E[2^(−A)], 0<=k<=n−1.
Here (n)_k denotes the falling factorial. The exact projected energy at kth degree after conditioning on total edge count is
    P_k = binom(n−1,k)^2 / binom(N,k), N=binom(n,2).
Indeed this conditioning is orthogonal projection onto invariants of all permutations of the N potential edge coordinates; the degree-k coefficient is the average of the likelihood coefficients. Thus
    M=1+Var(H/h)=sum theta^k T_k,
    P=1+Var(E[H/h | edge count])=sum theta^k P_k.
Both kth energies nonnegative, P_k<=T_k, and T_k<=2^k/k!. For k=0 both equal 1.

## Critical window

If k/sqrt(n)→a finite, A converges to Poisson(a²). To see this, its factorial moments count chosen adjacency pairs on the path of n−1 edge positions. A set of l such pairs with c consecutive runs covers l+c positions, has O_l(n^c) choices, and its inclusion probability is (k)_(l+c)/(n−1)_(l+c). Terms with c<l vanish for k=O(sqrt n). The terms with c=l have n^l/l! asymptotic choices and yield the corresponding Poisson binomial moments a^(2l)/l!. For a=0 the first moment already tends to zero. Consequently
    T_k/(2^k/k!) → exp(−a²/2).
For the projected term expand
    P_k/(2^k/k!) = ((n−1)_k)^2 / [2^k (N)_k].
The logarithm tends to −a²: the first two falling-factorial losses are each −k²/(2n) to leading order, while the denominator loss at N=Theta(n²) and the prefactor ((n−1)/n)^k tend to 0. Thus
    P_k/(2^k/k!) → exp(−a²).

For K~Poisson(2theta), M/e^(2theta) is the expectation of the first ratio at K (set it zero beyond k=n−1), and P/e^(2theta) the analogous expectation of the second. Both bounded by 1, so concentration of K handles moving k. If theta/sqrt(n)→c>0, then K/sqrt(n)→2c in probability, giving
    M/e^(2theta)→exp(−2c²),
    P/e^(2theta)→exp(−4c²).
Because theta grows, subtracting the constant 1 does not change their ratio.

If theta=o(sqrt n) but theta→infty, the same proof gives both normalized moments→1. If theta stays bounded away from 0 and infinity, pass to subsequences and use fixed-degree dominated convergence, giving M,P→exp(2theta_limit). If theta→0, the first projected variance term is 2theta(n−1)/n and total variance is at most exp(2theta)−1, proving ratio→1. This covers all subcritical sequences.

## Supercritical sparsity (including p much smaller than 1/n)

For all k<=n−1,
    log[P_k/(2^k/k!)] <= −k(k−1)/(n−1)+O(1),
uniformly in k: use log(1−u)<=−u in the numerator, and sum −log(1−i/N)=O(1) in the denominator. Jensen gives
    E 2^(−A) >= exp[−(ln 2) k(k−1)/(n−1)],
since E A=k(k−1)/(n−1). Hence
    P_k/T_k <= C n/(n−k) · exp[−(1−ln 2) k(k−1)/(n−1)].
For k≥L sqrt(n), this is uniformly O(exp(−c0 L²)) when k<=n/2, and exponentially small when k>n/2. Here C,c0 are absolute positive constants.

It remains to show the normalized total-energy mass of k<=L sqrt n tends to zero when theta/sqrt n→infty. Set K=floor(min(theta,n/4)); then K/sqrt n→infty and theta>=K. Fix l=floor(L sqrt n). The baseline weights (2theta)^k/k! are increasing through l, and the weight at K divided by the weight at l is at least 2^(K−l), since each multiplying factor 2theta/j>=2 for j<=K. Jensen gives the ratio T_K/(2^K/K!)≥(3/4)2^(−K/3) for large n (use K<=n/4). Therefore the sum of weights up to l divided by the single retained K term is at most O((l+1)2^(−2K/3+l)), tending to zero. The same holds after subtracting k=0. Averaging P_k/T_k against the total-energy weights now bounds limsup R_n by O(exp(−c0 L²)) for every fixed L; send L to infinity. This needs no lower bound on p.

## Observer distinction

For fixed p, the total relative variance tends to exp(2theta)−1, and the linear edge-count OCR tends to 2theta/[exp(2theta)−1]. For p→0 the linear fraction tends to zero even when the nonlinear conditional observer is asymptotically sufficient (use the k=2 contribution for a lower variance bound). Thus there is a genuine middle regime where a scalar nonlinear observer is sufficient but its linearization loses almost all of the signal.

The [physical onset of disjoint pairs](https://github.com/eliottcassidy2000/math/commit/b66eb408775ab49f6558e8fd25e759adc8978a81) and [shared endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943) distinguish a selected edge run from independent edges: the critical Poisson collision A gives the factor of two separating the two variance exponents. The [arbitrary-boundary hyperbolic hafnian](https://github.com/eliottcassidy2000/math/commit/1da980ec7e6ea6677ffde7dc9a1a200a72666ab1) treats a different signed tournament observable; its runs cancel when odd, unlike the positive undirected likelihood coefficients. No universal Hamilton-count or Collatz claim.
