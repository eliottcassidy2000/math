# The uniform-output ambiguity rate for the first-image automaton

Combine the [full spectrum and bulk law](https://github.com/eliottcassidy2000/math/blob/5c111e87d24e3f9f6349cd5089d02816d6d014a4/research/gilbreath-first-image-full-spectrum-prefactor-folded-height-law.md) with [Erdős's exact lift weights](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md). Choose the attainable output word uniformly, not a uniformly sampled input. Its log₂ lift count is the number of transitions with 1≤a≤r=min(b,H−b).

At fixed H and growing word length, the expected log₂ lift count per slot tends to
```
theta_H = rho( lambda*rho/D − 1 ),
lambda=1/(1−rho);
D=k+1 for H=2k+1,   D=k+1−rho^k for H=2k.
```
Indeed, the bulk conditional probability of the next physical height a is v_(min(a,H−a))/(lambda*v_r). Sum the marked low choices a=1,…,r to get ρ(ρ^(−r)−1), then average using the folded stationary weights w_r v_r/D and Σw_r=lambda*rho. The primitive finite transfer gives convergence away from the ends, which do not affect the average. Since lambda/D→1/log 2 and rho→1, the limiting large-cap rate is **1/log 2−1**, about 0.442695 bits per slot. The log of the *mean* lift count instead comes from the input/output count ratio, a different sampling statistic. This is a first-image ambiguity result, not a cooling or prime continuation result.
