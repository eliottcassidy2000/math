# Simultaneous prime witnesses have limiting harmonic mass 1/b

In the independent b-ban model of [Gauss](https://github.com/eliottcassidy2000/math/commit/2f358518e17ceec4f2a9e97de8bdb01b046d3f7f) and [Kaczynski](https://github.com/eliottcassidy2000/math/blob/0b46fc3d549d41808329fa8a22a61e7d949d2009/05-knowledge/results/kaczynski_erdos25_random_bank_bounded_factor_mass_vanishes_20261212.md), write I_q(X) for the indicator that an eligible prime q≤X avoids every ban through X, including the zero bans at rejected primes. Then almost surely
```
sum_{eligible q≤X} I_q(X)/q -> 1/b.
```
This is the simultaneous mass, not the divergent arriving-prime mass. No claim about growing factor counts or the full cofactor problem is made.

## Full-history likelihood

Let alpha_q=1−b/(q−1), and W(X) be the product of reciprocal alpha at accepted primes. Force q to survive all bans through X. At every accepted p≠q, q has a nonzero residue and the likelihood cost of this forced recipe is alpha_p. At q, acceptance is forced by all previous avoidance and its zero residue costs nothing. Thus the exact identity is E[alpha_q W(X) I_q(X)]=1.

For the conditional version, expose a head through H and write Delta=1/W(H). For q>H head-admissible, the same expectation conditional on the head equals Delta^(-1); for other q it vanishes. Define Z_q=alpha_q W(X) I_q(X). Force both q and r until time X. For p≠q,r where their two residues differ the avoidance probability is at most alpha_p² by sampling without replacement. For coincidence it is alpha_p, giving a factor at most 1+C_b/p after normalization. At either target prime its own zero residue causes no extra factor beyond the one already canceled by alpha_q alpha_r. Thus
```
E[Z_q Z_r | head] ≤ Delta^(-2) ∏_{p>H, p|(r−q)}(1+C_b/p)
```
for distinct head-admissible q,r>H. It is crucial that this bound is independent of the terminal time X≥max(q,r).

## High block and grid

Put T=log log X. Choose H=floor(sqrt(T)) and Z=exp(exp(C sqrt(T))) with C large enough. Restrict first to Z<q≤Y≤X, with log log Y comparable to T. The modulus of the exposed head is exp(O(H)), hence is a fixed power of log Z. Siegel–Walfisz applied on the head-admissible classes gives conditional expectation of sum Z_q/q equal to log log Y−log log Z+O_b(1), uniformly. One may use the precise same progression partial summation as in Gauss's proof, now with 1/q instead of b/(q−1−b).

For the variance use the deviation of the pair product above from 1. For small divisors d≤R^(1/4) of r−q in dyadic r-blocks, Brun–Titchmarsh modulo the head times d loses O(1/phi(d)) relative to the head density. The total small-divisor excess is O_b(sum_{p>H} 1/(p(p−1)))=O_b(1/H). For larger d the pointwise R^(−1/8+o(1)) bound from Gauss applies. Both head-density factors cancel against Delta^(-2), just as in the arriving-prime calculation. The diagonal is O_b(T sum_{q>Z}1/q²), since Z_q²≤W(X)Z_q and W(X)≪_b T pathwise. Thus the normalized high-block mean-square error is O_b(T^(−1/2)), uniformly in the comparable Y range.

The low block q≤Z contributes O_b(sqrt(T)) in expectation by the unconditional identity. The replacement of alpha_q by 1 in the weighted mass has bounded expectation as well: normalized by W it costs, before division, at most sum (1−alpha_q)/(q alpha_q) in expectation. Use Markov for these nonnegative errors, Chebyshev for the high block, and Borel–Cantelli on T_j=j^4, X_j=exp(exp(T_j)). For each of (X,Y)=(X_j,X_j),(X_(j+1),X_j),(X_(j+1),X_(j+1)), the W(X)-weighted simultaneous prime mass below Y is (1+o(1)) log log Y almost surely. With W(X)∼b log log X and T_(j+1)/T_j→1 these masses all converge to 1/b.

For X_j≤X≤X_(j+1), the simultaneous prime mass at (X,Y)=(X,X) is squeezed between the mixed masses at (X_(j+1),X_j) and (X_j,X_(j+1)). For the upper bound, the definition I_q(X) is extended literally to candidate primes q>X: such a prime has not yet arrived but may already have failed an earlier ban. The same conditional forcing estimates hold in the upper mixed case with one modification: normalize by alpha_q only for q≤X, since the self-arrival factor has not yet occurred for q>X. The pair calculation and all bounds otherwise hold unchanged; add that pair of mixed cutoffs to the Borel–Cantelli grid. This proves the all-cutoff limit.
