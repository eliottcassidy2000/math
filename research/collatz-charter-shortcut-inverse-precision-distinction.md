# Distinct Collatz inverse conventions give distinct precision cutoffs

A correction/extension of the [Plasma L14 charter tree](https://github.com/eliottcassidy2000/each-problem/commit/02df699194184af613a1b2a6aff1e9144e2f9871). **Proved.** The charter map and shortcut map must not be mixed: their O-branches differ by a factor of two, and only the charter O-branches cannot be consecutive. The uniform large-root minimax cutoff remains valid for the charter with the corrected carry proof below.

## Charter +/- rails

The forward charter map is x/2 for even x, 3x+epsilon for odd x (epsilon=±1). Inverse rails E(x)=2x and O(x)=(x−epsilon)/3, allowed when x even, x≡epsilon mod3 and the endpoint positive. O lands odd, so O cannot be consecutive. At depth j=e+o, any word has
    x=(2^e m−epsilon C)/3^o,
    C=sum_(i=0)^(o−1) 3^i 2^(number of E after the (i+1)th O).
At least i E's precede the (i+1)th O. Therefore
    C<=2^e sum_(i=0)^(o−1)(3/2)^i < 2^(e+1)(3/2)^o
        =2^(j+1)(3/4)^o <=2^(j+1).
For o=0 carry is zero. For m>2^(D+1), every nonempty prefix j<=D has 2^e−3^o a nonzero integer, so x<=m if and only if its multiplicative slope 2^e/3^o<=1, for both signs. Positivity likewise holds since 2^e m>C.

The large-root minimax predicate needs at most h=ceil(D log_6 2) odd inverse gates. Necessity follows from slope at the final step, 2^D/6^o<=1. Once h odd inverses are reached in a slope-safe prefix, fill the remaining positions by E: the intervening slopes increase up to the final 2^D/6^h<1 and remain safe. Thus admissibility of a certificate is determined by the first h ternary digits and parity of m: eventual period divides 2*3^h. No statement of minimality of this smaller period is made.

## Shortcut +/- rails: full tree has exactly 3^D period

The shortcut map has even x/2, odd (3x+epsilon)/2. Its inverse rails are
    E(x)=2x, O(x)=(2x−epsilon)/3, allowed iff 2x≡epsilon mod3.
All positive integers satisfying that congruence give positive odd O children. No root parity guard is required. O may be consecutive: e.g. on the plus rail 8→5→3. This is the main distinction from L14's charter.

For a word a root shift Delta propagates by 2^j Delta/3^o. Hence 3^D preserves the entire depth-D typed tree and all level sizes. Conversely r=v3(Delta)<D: set m=3^(r+1)−epsilon. Its successive all-O endpoints are
    x_j=2^j 3^(r+1−j)−epsilon, j=0,...,r+1.
The root shift trees agree through depth r, but at the unique word O^r the difference 2^r Delta/3^r is a 3-adic unit and the next O gate is lost. Every other depth-r word has fewer than r O and its gate agrees. Thus the level size at depth r+1 differs by exactly one. All periods are divisible by 3^D. The same test works after adding a sufficiently large multiple of 3^(r+1).

The eventual minimum-terminal *word set* also has least period 3^D. The all-O word has uniquely smallest slope (2/3)^D, all fewer-O slopes being at least three times larger. At m=3^D−epsilon plus a sufficiently large multiple of 3^D it is admissible and uniquely minimizes the terminal value; any shift with v3< D kills a gate, and no other all-O word can replace it. For fixed depth, ordering of affine words is eventually determined by slope then constant, so the full period is sufficient for the minimizing word set. Actual terminal values themselves are not periodic.

## Shortcut minimax: a different exponent and a corrected cutoff

At prefix j, endpoint is (2^j m−epsilon C)/3^o with
    C=sum_(i=0)^(o−1)3^i 2^(number of total steps after the (i+1)th O)
      <=2^(j−1) sum_(i=0)^(o−1)(3/2)^i <2^j(3/2)^o <=3^j.
Here putting O's first maximizes C; no mandatory separating E is valid. For m>3^D, comparing the endpoint with m is therefore exactly comparing slope 2^j/3^o with one, for both signs. Positivity holds too. The eventual minimax predicate needs at most h'=ceil(D log_3 2) odds: truncate after h' and complete by E, whose final slope is 2^D/3^h'<1. The predicate has eventual period dividing 3^h'. This differs from the charter 2*3^h. Again no claim of minimality of the smaller period.

These are backward precision and bounded-height predicate results, not a forward proof. The [Plasma L14 proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/g2_divergence/c1/L14_odd_children_rotation/_proof.md) uses precisely the charter gate; the [finite rational zero-center tree](https://github.com/eliottcassidy2000/math/commit/8d08938c7bf2b979f84f657b18685a965b52c5a1) uses the shortcut map with a rational domain. These three trees are not identical, and their different ternary precision exponents are genuine.
