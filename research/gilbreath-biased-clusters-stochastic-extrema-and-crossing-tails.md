# Biased Gilbreath cluster weights: one stochastic extremum, not two

Use the [2-adic cluster law](https://github.com/eliottcassidy2000/math/blob/d79d713a75fab8ff3c8fe533310273b998b3ddf2/research/hardy-gilbreath-uniform-cooling-window-both-sides-of-dyadic-time.md) and its sharp mean extrema. Let L be geometric(p) on {1,2,…} and take independent Bernoulli(θ) entrance hot bits on this run. For a time phase τ in the 2-adic integers, invertibly transform the word by the truncation of (1+z)^(-τ) and call its weight K_τ. Total heat in the limiting bulk model is a compound Poisson sum of such marks, with a phase-independent Poisson intensity λ.

## One side is sharp in stochastic order

For any fixed L and any bijection on binary words, the preimage of the Hamming ball B_k has the same cardinality as B_k. If θ<1/2 the probability of a singleton input decreases with weight, so B_k itself consists of the most likely inputs of that cardinality. Therefore the identity time τ=0 stochastically minimizes K_τ. If θ>1/2 it stochastically maximizes K_τ by the same argument with least likely inputs. Mix the inequalities over geometric L. Couple one common Poisson count and then marks by common independent uniforms in their inverse distribution functions; this extends each bound to total heat for every λ. No stochastic side is asserted to be strict at every threshold; the zero-event is always the same.

## The other side can cross

Take p=3/5. At τ=1, the output bits are prefix parity sums. At τ=−1 they are adjacent differences with an initial zero. Write v=1−θ. Their two-state mark generating matrices, with either previous output or previous input as state, respectively, are
```
M_+(z) = [[v, θz],[θ,vz]],
M_-(z) = [[v, θz],[vz,θ]].
```
With row e0=(1,0) and ones column 1, the mark PGF is p e0 M(z)(I−(1−p)M(z))^(−1) 1. Expanding its first three coefficients gives the following exact tails:
 
| θ | time phase | Pr(K≥2) | Pr(K≥3) |
|--:|--:|--:|--:|
| 1/4 | +1 | 11/98 | 121/3430 |
| 1/4 | −1 | 5/42 | 5/294 |
| 3/4 | +1 | 1/6 | 1/30 |
| 3/4 | −1 | 5/42 | 5/126 |

The inequalities cross in both biases. For θ=1/4, mean is uniquely maximized by +1, but −1 exceeds it at the threshold two. This rules out a phase that stochastically dominates all others, since that phase would have to maximize the mean. For θ=3/4, the unique mean minimizer −1 exceeds +1 at threshold three, ruling out a phase stochastically below all others.

This also supplies counterexamples for the compound Poisson heat, not only individual marks. Take λ=1/1000. For each tested threshold the probability is λe^(−λ) times the one-mark tail plus a term between zero and Pr(Poisson(λ)≥2)≤λ²/2. Every displayed nonzero mark-tail separation exceeds 1/200, so all signs persist. The mean shares the same unique extrema at positive λ. No claim is made here about crossing at all intensities, nor about the law of actual prime gaps.
