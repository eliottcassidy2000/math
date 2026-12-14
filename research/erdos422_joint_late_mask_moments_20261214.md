# Joint late-mask moments for Hofstadter Q

[Replay through 16,777,216 terms](https://github.com/eliottcassidy2000/math/blob/e4368359960970e87450aff61af94641c1a199e2/04-computation/erdos422_joint_late_mask_moments_20261214.js). This joins the [first-visit stopping ledger](https://github.com/eliottcassidy2000/math/blob/31d33206a496129bf297ebb0cf7f4c08794467f3/research/erdos422_record_repairs_20261214.md), [Cayley’s measured binomial moments](https://github.com/eliottcassidy2000/math/commit/481bb0f5b2986ff5e57c7c425afa8227bdd7fbb0), [Shannon’s sharp lower polynomials](https://github.com/eliottcassidy2000/math/commit/f4b3bce33393e4a461a602b86f05c49c27264f13), and [Parmenides’s sharp upper bounds](https://github.com/eliottcassidy2000/each-problem/blob/42b9b3916f2ac01356aa690d7442ca93116dcd36/erdos-422/sharp-poisson-two-occupancy-moments-all-orders.md). Finite support duality is the standard [discrete binomial moment problem](https://doi.org/10.1016/0166-218X(90)90068-N).

## Condition before applying the polynomial

Choose a uniformly random target label v in the band. Let C count its visits up to a stop, and let Y be the indicator of **at least one** visit to that label in a subsequent inspected interval. These are deliberately not independent. Write μ_j=E binom(C,j) and ν_j=E[Y binom(C,j)], including μ_0=1 and ν_0=θ=E[Y]. There are two useful formulas:

1. If P is any polynomial minorizing the indicator of C=0 on the possible occupancies, then the hole fraction surviving the whole interval is at least E[(1−Y)P(C)]. In the binomial basis, use **μ_j−ν_j** before applying the polynomial. A known early occupancy cap C≤K is retained in the unflagged population, so even-degree capped minorants are allowed.
2. If U majorizes that indicator, then the number of *new* repairs divided by band size is at most E[Y U(C)]. Thus only mixed moments ν_j, not separate marginal moments of late hit counts, control the subtraction term. This also works when Y is the raw number of late visits (it then upper bounds the indicator), but an exact hit mask avoids charging repeats.

The first identity is sharper than applying the same P before the stop and subtracting any majorant U: the improvement is E[Y(U(C)−P(C))]≥0. If only early moments and a late marginal θ are known, coupling the late mask to flag the original holes first attains the Fréchet loss: no correction smaller than min(θ, early hole fraction) is possible in general. It is the mixed ledger, not the marginal late clock, that buys a stronger result.

As a model case suppose μ_j=2^j/j! and ν_j=θ 2^j/j! through an odd order d≥3. Then the surviving-hole fraction is at least (1−θ)B_d, with B_d the sharp odd lower constant. It is sharp: take the matching early law and make the Bernoulli indicator independent in this example only. Independence is not assumed for the inequality. For interval choices expanding to include every late visit, convergence of these mixed moments together with θ bounded away from one would certify permanently absent labels at positive density when d≥5. Alternatively, at a finite later cutoff subtract any separate bound on still-later first hits. Neither asymptotic premise is proved for Q.

## Exact sharper finite certificates

For band [2^20,2^21), first stop at term 2^22 and use Y for visits afterward through term 2^24. There are 148,177 holes at the first stop, 26,247 distinct labels with Y=1, and 6,351 actual first repairs. The degree-six Poisson(2) upper polynomial with roots 1,2,3,4,6,7 applied to the **measured** mixed moments bounds these repairs by 44,719/7≈6,388.43. This does not assume a Poisson law for the flagged labels (their measured early mean is about 1.684).

The unflagged occupancies are bounded by 12. The following lower certificates use the exact measured μ−ν, as a percentage of the **whole** band, not just the unflagged portion:

| Degree | Positive roots of the normalized minorant | Certified holes |
|---:|---|---:|
| 5 | 1,2,3,6,7 | 11.210314% |
| 7 | 1,2,3,4,5,7,8 | 13.341311% |
| 8 | 1,2,3,4,5,7,8,12 | 13.484992% |
| 9 | 1,2,3,4,5,6,7,9,10 | 13.518711% |

Each polynomial equals one at zero and is nonpositive on integers 1 through 12: root one gives the negative factor, adjacent pairs never give a negative product, and the extra (1−C/12) is nonnegative. Each tabulated bound is **sharp given its measured joint moments and cap**: the replay constructs nonnegative Lagrange weights on zero and the listed roots, and their polynomial interpolation identity matches every measured unflagged moment through that degree. This is a separate finite certificate from fitting Poisson moments.

At term 2^24, the band still has 141,826 holes (13.525581%), unchanged since the earlier 2^23 check. The actual final band visit within this replay occurs at term 4,532,867, not at the end of the checked prefix. A later legal term could return to this band. The result does not prove global legality or settle [Erdős #422](https://www.erdosproblems.com/422).
