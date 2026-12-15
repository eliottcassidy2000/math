# Quantitative off-rail fraction by balancing length against pair weight

Extend the simultaneous progression-sieve argument in [these notes](https://github.com/eliottcassidy2000/math/blob/82d0b54f884f7adb720e638a7adce76924bf4d03/research/gilbreath-three-loss-all-cheap-gaps-short-interval-sieve.md) and [this companion proof](https://github.com/eliottcassidy2000/math/blob/ab83d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-three-loss-short-interval-forces-off-rail-gaps.md). In (A,A+Y], Y=A^(21/40), the fraction of consecutive gaps lying in 2+2H*Z_{≥0} is at most
`O(H^(-1/2) + log log A/log A)`,
uniformly in integer H>=1, for all sufficiently large A. In particular, not just a positive fraction but 1-o(1) of gaps disobey the rail whenever H and A both tend to infinity.

For D>=2, the number of compatible gaps longer than D is at most Y/D. For the rest apply the uniform prime-pair sieve to the progression, and sum its singular factors via the one-root divisibility test. Their total weight is O(1 + D/H + log(2D)). Thus the count of all compatible gaps divided by the Baker–Harman–Pintz lower bound for the total number of gaps is
`O(log A/D + (D/H + log(2D))/log A + (1+D/H) log A/Y)`.
Choose D = log A * min(sqrt(H),log A). Then all three terms obey the stated bound. For a union of r named primitive rails of common modulus 2H (shifts 2(a+Ht), 1<=a<=H, gcd(a,H)=1), the long-gap charge is unchanged and the short charge is multiplied by r. Taking D=log A * min(sqrt(H/r),log A), for 1<=r<=H, gives
`O(sqrt(r/H) + r log log A / log A)`.
This is an all-window asymptotic, not permission to numerically instantiate the implied constants or the lower-prime-count threshold.

Conceptual control: if all one knows is a short count O((Y/log² A)D/H) and a total-length bound Y, the square root is forced at the level of those two inequalities alone. Indeed, a hypothetical multiset with ~Y/(sqrt(H) log A) compatible gaps concentrated at lengths ~sqrt(H)log A fits both inequalities up to constants. Improving the exponent requires information beyond the cumulative short count and total length.
