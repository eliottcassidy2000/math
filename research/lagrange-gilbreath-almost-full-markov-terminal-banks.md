# Slowest Markov masks for all three almost-full dyadic banks

The [five-read switch](https://github.com/eliottcassidy2000/math/blob/1edf32021f513bdfe3cda0edae948fbccb691e65/research/lagrange-gilbreath-five-read-markov-slowest-mask-switch.md) is part of a general three-bank statement. Let K≥8 be a power of two and retain k=K−r of the terminal reads, where r=1,2,3. In a strictly positive two-state Markov chain let λ∈(0,1) be the nontrivial transition eigenvalue and μ the stationary sign mean. Then:

- Removing one read leaves two adjacent marked sites as a maximizing mask, up to rotations and complements.
- Removing two or three reads gives a competition between a two-site mask at distance d=2 or d=4, respectively, and a contiguous run of four. The two-site mask dominates exactly when μ²≤A/C, where

      A = λ²(1−λ²)(1−λ^(K−6)),
      C = (1−λ)²(1−λ^(d−1))(1−λ^(K−d−1)).

  If A/C≥1, the run does not strictly win in any positive chain. At K=8,d=4 this recovers the five-read switch. No claim is made for deletion of four or more reads.

## The restricted mask bank

Rows with low index t≥r in the Boolean Pascal matrix remain. This matrix is the subset zeta transform and is its own inverse in characteristic two. Hence a two-site mask {i,j} lies in the span if and only if the indicators that t is a submask of i and j agree for each t<r. The t=0 constraint also forces even total weight for every mask. For r=1 no bit restriction survives. For r=2 the forbidden coefficient indices are t=0 and t=1, so i,j must agree in bit zero. For r=3 the additional t=2 forces agreement in bit one. The shortest cyclic distances are thus 1,2,4, attained by {0,d}. The first four consecutive sites form the submask row at t=3, so that grouped mask is available in all three banks.

## Comparing the transfer spectra

Use the [signed-transfer maximum](https://github.com/eliottcassidy2000/math/blob/97c3264e3b58f9e129d1707c2c74e4acda563d95/research/weil-terminal-gilbreath-markov-bridge-exact-rates.md) and [grouped trace inequality](https://github.com/eliottcassidy2000/math/blob/e0d72e9763db830487fba31c79226eb10efb3079/research/cauchy-gilbreath-markov-full-bank-singleton-spectral-rate.md). In the reversible gauge write A=diag(1,λ), B=λI+(1−λ)vvᵀ, with v's first squared coordinate s=μ². All words have determinant λ^K and nonnegative trace (expand in rank-one factors); maximizing the trace maximizes their spectral radius.

For two selected sites at distance d the trace is

    (λ+(1−λ)s)² + λ^(K−2)(1−(1−λ)s)²
      + (λ^(d−1)+λ^(K−d−1))(1−λ)²s(1−s).

The last parenthesis is largest at the smallest cyclic distance, by convexity and reflection in K/2. For all other nonconstant masks, after taking the complement if needed, the weight lies between four and K/2. The grouped-word trace bound at weight h is λ^h+λ^(K−h)+s(1−λ^h)(1−λ^(K−h)); it decreases as h ranges from four to K/2. The grouped four exists and attains that upper bound. For r=1 the grouped two exists and the same monotonicity settles the comparison outright.

For r=2,3 subtract the grouped-four trace from the displayed two-site trace. The difference is a quadratic in s, equals A at s=0, vanishes at s=1, and has leading coefficient C, so the difference is (1−s)(A−Cs). This gives the switch claimed above. The equivalence with the slowest worst-endpoint Markov rate is the one in Weil's note. No actual-prime residue model is presumed.
