# Crossing residue palettes: a bounded atomic read count suffices at every cutoff

The [disjoint-or-identical palette extension](https://github.com/eliottcassidy2000/math/commit/d3971693e021f74c70c1e6c409d61acc9bf413b0) applies even when many screens share the same prime. Its restriction on the shape of the palettes can be dropped if, for each p and residue a, the number of screens i with a in E_ip is at most D. Assume as before a uniform bound L on ∑_p |E_ip|/p and η>0 on the product ∏_p(1−|E_ip|/p) from below. Each row of the progression bank must witness a match in every one of k screens on a prime dividing its modulus, and activation is not earlier than that modulus. Then the activated proportion A(X)/X is O_(D,L,η)(exp(−c_(D,L,η)k)) at every cutoff. This is a restricted theorem, not unrestricted Erdős #25.

## One prime: inflate atoms, not screens

Write w_ip=|E_ip|/p and β=1−η<1, so every w_ip≤β. Put λ=−log(1−β)/β (λ=1 if β=0). Replace the one uniform prime residue by independent Bernoulli coins, one per actual residue, with rate 1−exp(−λ/p). A screen is marked at this prime when at least one of its allowed atoms has a successful coin. This preserves reuse of an atom across crossing palettes. In a product of screen match indicators over a nonempty set I, let x=|∩_(i in I)E_ip|/p. The true expectation is x. In the independent model the event that the product equals one contains the event that a coin hits their common intersection. The latter has probability
```
1−exp(−λx) ≥ x   for 0≤x≤β.
```
The inequality is concavity with equality at the endpoints. The λ inflation is optimal for this uniform rate prescription given only the cap β, if a single palette of measure β is allowed. One can instead use the maximum palette size at the current prime in λ. The coin probability at a screen is 1−exp(−λw_ip); its total mean across primes is at most λL and its all-miss probability at least η'=exp(−λL).

Freeze the other primes. If S_i counts the matching primes up to Y, the positive odd Bonferroni polynomial Q_R(S_i)=1+binom(S_i−1,R) for S_i≥1, zero at 0, is increasing. It is therefore affine with nonnegative coefficients as a function of that prime's binary mark. Expanding the product over the selected screens gives nonnegative combinations of products just compared. Replacing one prime at a time increases the Haar mean. In the resulting independent model, each residue coin is read by at most D screen functions, even if arbitrarily many use its prime. Apply the [product-space read-count Hölder argument](https://arxiv.org/abs/1205.1478) as in the preceding note, with these inflated marginals.

## The integer cutoff carries over

At a real integer, one prime witnesses at most D screens. With Y^(b+1)>X an activated row can therefore lose at most Db of its marked screens when the witnesses above Y are discarded. Sum over j-subsets of short screens and divide by binom(k−Db,j). Expanding their Q_R products charges the same CRT endpoint error as before: for B_i=∑_(p≤Y)|E_ip| the number of terms is bounded by ∏_(i in J)(1+B_i)^R, and each compatible signed CRT term costs at most one endpoint. The crossing model is used only for the Haar mean, never for the endpoint.

For each inflated screen count S, independence across primes and Q_R(s)≤2^s give
```
E Q_R(S)^D ≤ 1−η' + 2^(−R) exp(λL(2^(D+1)−1)).
```
Choose odd R large enough for the second term to be at most η'/2. Let ρ=(1−η'/2)^(1/D), d=(1+ρ)/2, and j=floor(εk) with ε≤(1−ρ)/(2(4DR+1)). Below 2^(k/D) there are no activated rows; otherwise for j≥1 set Y=X^(1/(4Rj)), b=4Rj. Then Y≥2, (1+B_i)^R≤Y^(2R), and binom(k−Db,j)/binom(k,j)≥d^j. These give
```
A(X)/X ≤ (ρ/d)^j + 2^(−k/(2D))d^(−j).
```
Both terms decay exponentially; small k where j=0 is absorbed in the constant.

## Strict applicability and a check

At each prime p>2k, let screen i have E_ip={i,i+1} for i=1,...,k. These palettes cross but have atomic read count two. Choose a finite common pool of more than 2k primes with reciprocal mass between 1 and 2 (choose the primes large and stop after crossing 1). As in the preceding bank, use all k-element subsets with increasing primes marked by residues i in increasing screen order. This produces distinct moduli, bounded total screen mass, and a uniform miss probability. No two disjoint supports can both meet every k-subset because each hitting support must have size at least |P|−k+1>|P|/2. The old palette rule is violated at every prime; the new cutoff bound applies.

An exact local check used all 690 ordered triples of two-element palettes over F_5 with atomic read at most two, and each of the seven nonempty screen subsets. Independent rational coin probability 2/5 dominates the stated rate (and 1−exp(−2x)≥x for x≤2/5). All 4,830 comparisons of the categorical joint mark probability with the coin law pass.
