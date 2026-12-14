# Precision later costs strictly more in the frozen tournament lift

This extends [Hadamard’s exact constant-modulus reserve](https://github.com/eliottcassidy2000/math/commit/96c290a407ab19979fc8821c734f1e8e3082c97c) and [Euler’s sharp height law](https://github.com/eliottcassidy2000/abstract-structures/commit/980be711fe93592bf38432176bf2e128792ba007). Keep the old boundary frozen, and allow all new comparison signs online as before. At step j the adversary can request any new raw residue modulo M_j, with the positive moduli scheduled in chronological order. This is a statement about finite comparison tournaments, not prime-gap realizability.

Let a_0=1 and a_k=Σ_(i=0)^(k−1) binom(k,i)a_i, the ordered Bell numbers. For t steps and L≥0 put

    W_(t,k)(L) = binom(L+t,t−k) [1+Σ_(h=1)^(k−1) binom(L+k,h)a_h],
    B_(M_1,...,M_t)(L) = 1+Σ_(k=1)^t M_k W_(t,k)(L).

A frozen n-entry boundary c sustains the requested schedule exactly when, for each depth j with L=n−1−j,

    c_j ≥ B_(M_1,...,M_t)(L)
          + Σ_(i>j) binom(i−j+t−1,t−1) c_i,

with just positivity for t=0. In particular the one-vertex seed is exactly 1+Σ_(k=1)^t binom(t,k)a_k M_k. At t=3 the coefficients are (3,9,13), so schedules (2,5,7) and (7,5,2) need starting heights 143 and 93. The same local precision multiset need not have the same integral budget.

## Derivation and adversarial ordering

The coefficients of lower entries are the same as in the fixed-modulus proof. At the first step choose the new deepest entry y in M_1 consecutive integers starting at B_(M_2,...,M_t)(0). It can supply the required residue, since the new raw entry is affine in y with coefficient ±1. The worst sign chart for any old inequality is minus at that edge and plus below it, so necessity and sufficiency give the exact recursion

    B_(M_1,...,M_t)(L)
    = B_(M_2,...,M_t)(L+1)
      + binom(L+t,t−1) [B_(M_2,...,M_t)(0)+M_1−1].

The top of the M_1-integer interval is necessary because if a worst chart cuts the interval shorter, it cannot serve all raw residue classes. Positivity and all other sign charts follow from the same all-plus upper envelope. This is a backward viability argument for each frozen boundary, not just a construction from an adjustable seed.

Unroll the recursion. The term introducing M_j has factor binom(L+t,t−j). At L=0 the coefficient of M_k is therefore binom(t,k) times [1+Σ_(j=1)^(k−1) binom(k,j)a_(k−j)], which is a_k by its recurrence. Applying the same substitution at arbitrary L and factoring by binom(L+t,t−k) gives the displayed W.

The weights strictly increase with k **at every depth**. Put H_k(L)=1+Σ_(h=1)^(k−1)binom(L+k,h)a_h. Then

    H_(k+1)(L)/(L+k+1)
        = 1/(L+k+1)+Σ_(h=0)^(k−1)binom(L+k,h) a_(h+1)/(h+1)
        > H_k(L),

since a_(h+1)≥(h+1)a_h by the ordered Bell recurrence. Combining with the ratio of the binomial factors gives W_(t,k+1)(L)/W_(t,k)(L)>t−k≥1. By pairwise interchange, decreasing precision is cheapest and increasing precision is most expensive, simultaneously for all boundary inequalities.

If an adaptive adversary instead has a total modulus budget S≥t, the exact worst schedule is (1,…,1,S−t+1). All excess budget is more expensive at the end. This remains true even if the later moduli are initially unknown: after the announced current modulus, apply backward viability with the residual budget, maximized at its last step. Conversely the adversary can commit to the worst fixed schedule. Compatible simultaneous congruences at a step may be represented by their joint lcm modulus; incompatible requests are not part of the game.

## The last few steps carry a Poisson profile

For an apex, normalize the weights binom(t,k)a_k to sum one, and label position by its distance j=t−k from the last request. Euler’s asymptotic for a_t gives, at fixed j,

    binom(t,j) a_(t−j) / a_t → (log 2)^j / j!.

The total unnormalized mass divided by a_t tends to 2 (indeed Σ_(k≥1)binom(t,k)a_k=2a_t−1). Hence the normalized weight profile converges in total variation to Poisson(log 2). The last request carries asymptotically one half of the full precision budget; the penultimate carries (log 2)/2. This is a uniform description for bounded modulus schedules, including schedules depending on t. It is about the cost of universal online choices, not about the cost of a specified continuation.

The [replay](https://github.com/eliottcassidy2000/math/commit/e330600d96cd8c0c080aeccc04f9570328728f6c) compares the closed formula with the recurrence in 2,160 scheduled cases and with bounded independent minimax in 360 small games.

**Archive transfers.** The [literal Fubini boundary](https://github.com/eliottcassidy2000/math/commit/e4bcf96619f77200ef0803f186ea7072de59d0c1) cautions that an independent product decomposition is not a temporal transport; here the chronological weight is measured explicitly. The [semilinear determinant pentagon](https://github.com/eliottcassidy2000/math/commit/d5c5752f608899bac511a954ac97e7b5c213fdfd) separates preservation of an unlabelled object from preservation of the labels, as the two equal-multiset schedules do here. The [Krawtchouk minorant](https://github.com/eliottcassidy2000/math/commit/6d53e762825c9170c140ea34618a6fd9d88469f9) keeps the actual positive coefficients rather than bounding their degree alone; here their strict order yields the adaptive budget law.

## The Poisson profile is uniform over all boundary depths

[Hadamard independently found the same exact weights and ordering](https://github.com/eliottcassidy2000/math/commit/80c84c76408a449da72e86c42695fbab34e5ab17). The limiting profile is not confined to the apex: it remains Poisson(log 2) uniformly over *every* L≥0, even L growing with the horizon.

Put λ=log 2 and R_(h,s)=(a_(h−s)/a_h)(h)_falling_s. Euler's asymptotic implies R_(h,s)→λ^s for each fixed s and a uniform bound R_(h,s)≤Kλ^s for 0≤s≤h, by taking the ratio of a_n/n! at the two indices. Define

    Φ_(h,L) = Σ_(s=0)^h R_(h,s) / (L+2)_rising_s.

By reversing the sum in H_k(L),

    H_k(L) = binom(L+k,k−1) a_(k−1) Φ_(k−1,L).
    W_(t,t−j)(L)/W_(t,t)(L)
      = [R_(t−1,j)/j!] · [Φ_(t−j−1,L)/Φ_(t−1,L)].

The first identity is a ratio of ordinary binomial coefficients; the second uses the identity for choosing successive subsets. The Φ sums converge uniformly in L to Σ_(s≥0) λ^s/(L+2)_rising_s, because the denominator is at least (2)_rising_s and the ratio bound is uniform. They are bounded above by an absolute constant and below by one. Consequently for fixed j the displayed weight ratio tends to λ^j/j! uniformly in L, and is dominated by K'λ^j/j! at every j. Summation and normalization prove total variation convergence to Poisson(λ), uniform over L. In particular even a boundary very far above the current apex assigns asymptotically one half of its affine precision weight to the final request.

**Bits budget instead of modulus sum.** If an adaptive adversary is allowed a product budget ΠM_i≤P (equivalently a logarithmic total precision budget), the exact worst schedule is again all ones except for the final request, now of modulus ⌊P⌋. Indeed Σ_i(M_i−1)≤Π_i M_i−1. With increasing weights this bounds every boundary by the late-spend schedule, which attains the bound. The robust online argument applies with the residual product budget after each announced modulus.
