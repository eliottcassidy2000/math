# Exact census and last-return law for positive phase ratios

Fix 0<ρ<1. Let f_n be the number of distinct analytic ratios G_x/G_y when both addresses have at most n bits, padded by zeros. This is a census of functions, not of roots.

The exact generating function is
```
F(z)=sum f_n z^n = (1/sqrt(1−4z) − z)/(z² + sqrt(1−4z)).
```
In particular f_n ~ 16·4^n/sqrt(πn). The first counts, starting with n=0, are 1,3,13,53,211,837,3319,13161,52195,207043. A direct reduced-ledger census of all ordered pairs agrees through n=8.

## Decomposing the exact quotient

Use [Euler's exact Ferrers invariant](https://github.com/eliottcassidy2000/math/blob/93dfdceb0b68fc8b4d8d87f47360900e3a1432e9/research/gilbreath-phase-ratio-exact-positive-bias-ferrers-equivalence.md). At rank difference zero, a neutral gap of L equal bit-pairs *before departure* has L+1 canonical choices, one per common count. Its series is D=(1−z)^(−2). At nonzero difference, 00 is forced invisible, while 11 is visible with unequal ranks. All four possible steps away from zero are thus identifiable in a ledger once the time is marked. If a neutral gap is terminal, its height is invisible and it has just one representative for each L; its series is T=(1−z)^(−1). This terminal rule matters even at n=1.

The unrestricted labeled difference walk has increments +1 or −1 in one way each and zero in two ways. Starting from +1, its first-hit-to-zero series R solves R=z(1+2R+R²), by decomposing the first step and using the one-level crossing decomposition starting from +2. A complete excursion from zero has series C=2zR=1−2z−sqrt(1−4z). A departure not yet returned has series B=(2z−C)/(1−4z): subtract words with a completed first return from all words with a departure. Thus F=(T+DB)/(1−DC), giving the asserted expression. All decompositions are of canonical ledger representatives, so no unrecorded multiplicity enters. At z=1/4, D=16/9 and DC=8/9; by positivity there is no vanishing renewal denominator on that closed disk. The sole dominant square-root singularity gives the stated coefficient asymptotic, using the central binomial series.

## A typical quotient class has a finite returning history

Under the uniform law on length-n quotient classes, the number K of completed excursions before the last departure converges to
```
P(K=k)=(1/9)(8/9)^k,  k≥0.
```
In the limit, conditional on K=k, the k completed neutral-gap/excursion cycles are independent. Each particular cycle word of length l has probability 4^(−l)/(8/9); the final neutral gap is independent and has length L with probability (L+1)(3/4)²4^(−L). Its common weight is uniform in {0,...,L}. To prove these claims, fix any such history of total length s, ending before the final departure. The number of completions is [z^(n−s)]B(z) ~ 4^(n−s)/sqrt(πn). Hence its limiting probability is 4^(−s)/16. These limits sum to one because D(1/4)/(1−D(1/4)C(1/4))=16. This proves tightness on the countable history space as well as convergence and accounts for the terminal-without-departure exception.

In particular the time J of the last zero before the final departure has limiting probability generating function
```
E[t^J] = 1/(t²+16 sqrt(1−t)).
```
Its tail is asymptotic to 16/sqrt(πj), by taking (1−E[t^J])/(1−t). Thus the returning history is tight but its limiting mean length is infinite. The distinction is invisible to a single fixed-depth survival count. This census and renewal law are only claimed for positive bias: the negative spill may identify words differently.

Archive transfers: [Ferrers–Zeckendorf blocks](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) retain the occupied count while moving positions; [Golay centroid fibers](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivate uniform sampling in the quotient rather than its raw fibers; [Collatz first-hit ledgers](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) motivate marking departure and reentry separately.
