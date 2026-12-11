# The moving-clock bank reaches log p / log log p by stratifying the kernel sieve

[Gauss's truncated sieve](https://github.com/eliottcassidy2000/math/commit/3e65ae1804aab612fd729e63994b59dc62f681d1) and [Euler's reproducing-kernel improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797019115985119) reached order log p/(log log p log log log p). The extra log log log p is not needed. Apply the same kernel separately to the failure gates in each dyadic prime band. The cost depends on the **log-weighted** failure expectation, rather than on its unweighted total multiplied by the largest price.

Let s be the bank size and s_+ the number of split carrier requests. Assume the [quadratic signs are consistent](riemann_moving_translated_clock_collision_parity_graph_20261211.md), with rank r. For any fixed eta>0 the full uniform asymptotic count holds when

    s+s_+ <= (1/4-eta) log p / log log p.

In particular this allows c log p/log log p for every c<1/8 regardless of split pattern, and every c<1/4 when all requests are nonsplit. The main term is unchanged:

    p 2^(-r) rho(p-1)^s product_b rho(h_b),
    rho(n)=product_(odd l|n)(1-1/l).

This is for primitive translated inputs and maximal clocks, not for the extra polynomial outputs whose odd tests can be dependent.

## A separate kernel in each prime band

For a gate g at odd prime l let b_g be the bad-event bit, with model q_g=1/l; the model makes the bits independent. For every monomial in distinct bits, the [odd-sheet cover count](riemann_moving_clock_odd_kummer_independence_under_collisions_20261211.md) gives the model main term times p 2^(-r), with O(s sqrt(p)) error, uniformly in the subset. All subsequent polynomials can be reduced modulo b_g^2=b_g without increasing their coefficient l1 norm.

In a band J={g:2^j<=l_g<2^(j+1)} write G_j=|J|, X_j=sum_J b_g, lambda_j=sum_J q_g, and mu_j=Prob(X_j=0). Set

    d_j=min(G_j, ceil((1+delta)lambda_j+C_delta log log p))

for a fixed small delta>0 and sufficiently large C_delta. Take the degree-d_j normalized kernel at the zero word, as in Euler's construction:

    Q_j(b)= [sum_(S⊆J, |S|<=d_j) product_(g in S)(q_g-b_g)/(1-q_g)]
              / [the same expression at b=0].

Its elementary tensor orthogonality gives Q_j(0)=1 and E Q_j^2=mu_j/Prob(X_j<=d_j). Put U_j=Q_j^2 and L_j=(1-X_j)Q_j^2; these sandwich I_j=1_(X_j=0). The expected gap is at most G_j mu_j Prob(X_j>d_j)/Prob(X_j<=d_j). If d_j=G_j it vanishes; otherwise Chernoff makes the relative gap O((log p)^(-3)), since G_j=O((log p)^2) and C_delta can be chosen large.

For primes above R=(log p)^2 use one tail group with U=1 and L=1-X_tail. Its expected gap is o(1): each order n<=p+1 contributes at most log(p+1)/(R log R) to the tail reciprocal sum, and there are 2s orders. There are O(log log p) nonempty dyadic bands up to R.

Combine the upper polynomials by U=product_j U_j. A valid lower polynomial is

    L=U - sum_j (U_j-L_j) product_(i!=j) U_i.

Indeed telescope U-product I_j and bound every other I factor by its nonnegative U factor. In the independent model the relative gaps add up to o(1), so both expectations are mu(1+o(1)), where mu is the full model success probability.

## Count cost and carrier budget

Each factor (q_g-b_g)/(1-q_g) has coefficient norm at most 2, and the normalizing denominator is at least one. Therefore

    log ||Q_j||_1 <= d_j log(2e G_j/d_j) + O(log(G_j+1)).

Here use binom(G,k)<= (eG/k)^k and that k log(2eG/k) grows up to G. Also d_j>=lambda_j and G_j/lambda_j<=2^(j+1), so the price per degree is at most (j+1)log 2+O(1). Since d_j<=(1+delta)lambda_j+O_delta(log log p), summing the additive rounding and slack costs O_delta((log log p)^3)=o(log p) in the exponent. Multiplying the local squares and the global lower correction costs, for either envelope,

    log ||U or L||_1 <= 2(1+delta) sum_g q_g log l_g + o(log p).

The O(1) band slack contributes O(sum_g q_g)=o(log p); the extra (1-X) factors in the global sum contribute only the log of a polynomial in the gate count. By Mertens' first theorem and the divisor log budget,

    sum_(l | p^2-1) log(l)/l <= log log p + O(1);

split at log p, then bound the large-prime tail by log(p^2-1)/log p. The odd prime divisors of p-1 and p+1 are disjoint. The former are repeated s+s_+ times across the order tests, the latter s-s_+ times. Thus the weighted failure sum is at most (s+s_+)(log log p+O(1)).

Now the accumulated curve-count error is at most p^(1/2+o(1)) exp(2(1+delta)(s+s_+) log log p). For delta small relative to eta it saves a fixed power of p. Meanwhile r<=3s=o(log p), and -log mu=O(s log log log p)=o(log p) by Mertens' reciprocal sum and the same divisor split. The predicted main term is p^(1-o(1)), so the sandwich yields the uniform relative asymptotic. The proof also gives the sharper bank-specific sufficient budget sum_g q_g log l_g <= (1/4-eta) log p in this size regime.

Replay: 31,784 states in 144 independent failure models with 461 local bands, including different kernel degrees and bins, checked both the pointwise product sandwich and its model expectation ordering.
