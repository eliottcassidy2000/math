# Fixed unequal phase groups: the exact linear cost

The [polynomial-size group law](https://github.com/eliottcassidy2000/math/blob/b92454406da040b091bc8c85ed320aeac8d77ebd/research/gilbreath-repeat-density-polynomial-shared-phase-groups.md) has two asymptotic scales. A fixed number of macroscopic groups is a different regime: the cost of finding a gap and the costs of collapsing different phases now appear on the same scale. The exact linear term reads the group weights.

Fix a word H with s≥2 marks. Put m copies in r fixed independent groups, with size fractions tending to positive λ₁≥⋯≥λ_r, totaling one. Each group shares one uniform internal phase, while every copy has its own independent uniform shift. Define C_m by the integral of −log Pr(G_m>1/u) from 1 to sm, where G_m is the maximal circle gap. Put

    A_b = s − (s−1) Σ_(i≤b) λ_i,     b=0,…,r,
    t_b = min((s−1)λ_(b+1), A_b/2),  b=0,…,r−1,
    Φ(A,t) = A log(A/t)−A+t for t<A, and 0 otherwise.

Then

    C_m = m(log m−log log m) + K m + o_H,λ(m),
    K = Σ_(b=0)^(r−1) [t_b + Φ(A_b,t_b) − Φ(A_(b+1),t_b)].

For equal fractions with r≥s−1 this simplifies to

    K=s log s−(s−1)log((s−1)/r).

One group recovers s log 2. For a three-mark word, two equal groups give 3 log 3, but splitting 3:1 gives 2 log 2 + (3/2) log 3. Only the group weights and the number of marks survive at this order, not their spacing.

## The critical-scale rate

Put U=m/log m and u=tU. The pointwise limiting negative-log rate, divided by log m, is

    F(t) = min_(0≤b≤r) [b + (A_b/t−1)_+].

An exceptional group phase means that two distinct marks on its internal circle lie within v=1/u, a condition of measure O_H(v). Condition on the phases. For nonexceptional groups the forbidden shift measure for an empty test arc is exactly s v; for exceptional groups it is at least v. If b specified groups are exceptional, the probability of that phase event is O_H(v^b). Union bound over which of the ms marked starts defines the gap, conditioning on that point's translation and on every phase; only that single copy's shift is dropped. This gives the probability upper bound for each subset with exponent b+(A/t−1)_+, where A is s minus (s−1) times the subset's mass. The cheapest size-b subset consists of the b largest groups. The actual group fractions may differ from their limits by o(1), which changes these exponents by o(1).

For the matching lower bound choose those b phases to collapse their words into arcs of length O_H(v/log m), at phase cost m^(−b+o(1)). For the other phases no restriction is needed. Conditional on the phases, order_H,r u test arcs can be retained with pairwise disjoint forbidden shift sets for **every** group: from a regularly spaced grid, conflict degree is bounded by a constant times the number of ordered mark pairs across the finitely many phase tests. For retained tests the empty indicators have nonpositive covariance by independence of translations and disjointness in each group. Their expected count is at least m^(1−A_b/t+o(1)), so the second moment yields the desired exponent, including the truncation at zero. This proves the rate.

## Integration and evaluation

Below ηU, the independent anchors retain the same lower bound as in the [one-phase linear term](https://github.com/eliottcassidy2000/math/blob/f214337676be1672ea49d5af0b5e4e48e432ca5e/research/gilbreath-distant-copy-repeat-density-exact-linear-term.md). For an upper bound on the negative logarithm collapse each of the fixed r phases into an interval of length (1−1/u)/(4m), and use just one test arc. The added log cost of those phases is O_H,r(log m + |log(1−1/u)|). Together the bounds replace this part by the one-anchor integral with error O_H,r(ηm)+o(m). That integral is m(log U+log η+1)+o(m). On compact critical-scale intervals apply dominated convergence to F(t). Above T U with T>s the disjoint-test argument applies uniformly in every phase and gives probability 1−o(1), so the tail contributes o(m). It follows that K=1+lim_(η↓0)[log η+∫_η^s F(t)dt].

For adjacent branches F_b(t)=b+(A_b/t−1)_+, their comparison switches at t_b: below it F_(b+1)≤F_b, and above it F_b≤F_(b+1). To check this compare in three regimes t≤A_(b+1), A_(b+1)≤t≤A_b, and t≥A_b. The switch is either A_b−A_(b+1) or A_b/2, whichever is smaller. The t_b are nonincreasing in b, so pointwise the minimum equals F_r plus the negative adjacent differences F_b−F_(b+1). The F_r integral and the logarithmic normalization give r s. For each b the negative difference is integrated only from t_b to s; its integral is −s+t_b+Φ(A_b,t_b)−Φ(A_(b+1),t_b). Summing cancels r s and gives the formula. Equal fractions with r≥s−1 have one common switch t=(s−1)/r≤1, so the Φ terms telescope.

As a consequence K is Schur-concave in the group masses: a more concentrated mass vector in majorization order has larger upper partial sums, hence each A_b is no larger and the full F(t) is no larger. This compares random translation models with retained group marks; it is not an assertion about the least arithmetic repeat period or occurrence among primes.
