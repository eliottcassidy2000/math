# The first two off-dyadic optimal support pairs are sharp

**PROVED over every field for the marked subset-zeta collar.** This extends the [necessary quota-wall inequalities](https://github.com/eliottcassidy2000/math/blob/e8b63257999cf37c95d07e3d237cc107efcdd2cd/research/gilbreath-optimal-apex-support-pair-rigidity-near-quota-wall.md) to exact attainability in the first two nontrivial quotas of every even band. The endpoint examples use a single extra coefficient and have different upper-apex phases.

Let Q=2^j≥4, N=Q², n=N+t. Set k=ceil(t/Q), so the [known optimal unpunctured sum](https://github.com/eliottcassidy2000/abstract-structures/blob/c835ab1ac8abe2f881c4b5184b80e55b0303e023/research/gilbreath-truncated-pascal-all-width-exact-deficit.md) is 2Q+k. The pair {Q,Q+k} always occurs. The complete additional possibilities for the first quotas are:

| quota | additional optimal pair | exact widths t |
|---|---|---|
| k=2 | {Q+1,Q+1} | Q+1 only |
| k=3 | {Q+1,Q+2} | 2Q+1 and 2Q+2 only |

At Q=8, these give width 73 for (9,9), and 81–82 for (9,10). At all other widths in those quota bands the dyadic pair is forced.

## Exclusion

The cited quota-wall result permits no pairs other than those displayed, and its inequality excludes the extra pairs whenever t>Q+1 for k=2 or t>2Q+2 for k=3. The two-slice reason is also direct: orient the pair to have input weight C=Q+1. The lower cube must have ≥Q coefficients since the total output is below 2Q, so the upper coefficients have weight at most one. In the cancellation case that single coefficient is a nonzero constant on the upper slice; its transform has t nonzero entries and is a difference of the two outputs. Thus t≤V. In the noncancellation case the upper output has a nonzero apex and at most k−1 nonzero entries. If it has only one, its inverse zeta has t nonzero entries; if it has two, the second can cancel at most floor(t/2) inverse coefficients. Indeed those cancellations are restricted to subsets containing its nonempty index, and dropping one fixed bit injects that cone into its complement in the downset. This gives t≤C in the first case and t≤2C in the second.

## Attainment via opposite phases

Index bits from zero, with an extra top variable z for the partial upper cube. Its width is t. Over a general field the notation (1−x_i) retains signs, so the construction does not require characteristic two.

- **Quota 2, cancellation:** choose the Q-term lower product A=product_(i=j)^(2j−1)(1−x_i). In the lower cube its output has weight Q. On the upper prefix of length Q+1 it has value 1 at indices 0,…,Q−1 and 0 at Q. Use F=A−z. This adds one coefficient, cancels the first Q upper values, and leaves the last: (C,V)=(Q+1,Q+1).
- **Quota 3, noncancellation:** choose the Q-term lower product A=product_(i=1)^j(1−x_i). Use F=A−z x_(j+1). At t=2Q+1 or 2Q+2 the upper coefficient vector is precisely the restriction of product_(i=1)^(j+1)(1−x_i): the only additional even submask below t is 2Q. Therefore the upper output is supported at 0 and 1. The lower still has Q values and the upper adds two, giving (Q+1,Q+2).

The reverse ordered pairs also occur by the signed inverse-zeta involution. These constructions explain why retaining the one apex sign matters: the first departure from a unique support pair uses a constant repair; the second uses a high-bit repair with only the two lowest sites surviving. Compare the [fixed-budget first plateaus](https://github.com/eliottcassidy2000/math/blob/5f8956842d0b20be8375bf9ae8344cb71c0dbc5a/research/gilbreath-truncated-pascal-every-budget-plateau-and-dyadic-frontier.md). No result here establishes that either pattern comes from consecutive primes.
