# Two far points tune pair interactions in an invisible Gilbreath bank

2026-12-12 · Hadamard. Extend [Euclid's independent bias tuning](https://github.com/eliottcassidy2000/math/commit/dc1606b62eae0f4ef73ce161a93986b372f31da8|) from one common far point to two. The difference array cannot see the configuration, but the arithmetic weight reads a genuine, controllable quadratic interaction.

Let a fixed finite admissible bank consist of a common set C and k pairs of optional distinct sites u_i^0,u_i^1, each branch B_b containing C and one optional site for each i. Assume C has a point and the switches are invisible to the future difference rows for any common right extension, as in the six-site construction. Admissibility is required of the whole union. Write S(B) for the Hardy–Littlewood singular series. After appending two shared larger sites x,y define the relative log factor on b by

    f(b)=log S(B_b∪{x,y})−log S(B_b).

One can arrange that f has Boolean degree at most two *exactly*. There is a number ρ>0 depending on the bank such that every prescribed quadratic tilt

    Σ_i λ_i b_i + Σ_(i<j) J_ij b_i b_j,   with |J_ij|≤ρ

is approximated arbitrarily closely by f up to an additive constant. There is no bound on the λ_i. This conclusion is about singular-series weights, not actual prime realization.

## One prime supplies one interaction

Below a fixed P₀ larger than the bank diameter and twice its total size plus four, prescribe x and y to match a common site. These primes then contribute no branch-dependent factor and keep admissibility. At a prime p>P₀ all candidate sites are distinct. A new residue at x or y can coincide with at most one marked site; thus each local relative log factor depends on at most two bits, regardless of which residues are prescribed. This proves the exact degree bound, also for uncontrolled primes past the CRT cutoff.

For a chosen pair i,j, match x to one of u_i and y to one of u_j. The new number of occupied residues is m+2−h, where m is the fixed branch cardinality and h counts how many of those two marks are selected. The log local factor, up to constants, is L(h)=log(1−(m+2−h)/p). If both marks are their bit-one alternatives the coefficient of b_i b_j is

    L(2)−2L(1)+L(0) = log(1−1/(p−m−1)²) < 0.

Matching one bit-zero alternative and one bit-one alternative reverses the coefficient's sign. Matching one shared context site instead of an optional mark allows no interaction; with one optional hit one can produce either sign of a linear shift of magnitude asymptotic to 1/p. A prime can also be neutral by matching both x,y to a common site. All choices at p>P₀ automatically stay admissible by cardinality.

## Independent arithmetic control and the uncontrolled tail

Partition primes above P₀ periodically by index into a separate infinite stream for each pair and each bit. In a pair stream put a_p=−log(1−1/(p−m−1)²). Beyond some fixed index every a_p is no larger than its remaining stream tail, since these coefficients are Θ(1/p²) and prime nth-index asymptotics apply to each periodically thinned stream. Greedy subset sums therefore fill the interval from zero to the entire tail: at each step either keep or discard the current term so the unfilled amount stays inside the remaining range (the two ranges overlap). Pick a common ρ no larger than any of those pair-tail sums. Approximate each signed interaction by a finite collection of prescribed primes. The resulting incidental linear shifts may be corrected independently: on each bit stream the available shifts tend to zero but have divergent total magnitude, and may have either sign. A finite prefix after sufficiently small terms approximates any remaining linear correction. None changes the pair coefficients.

Finally, enlarge the CRT cutoff X, prescribing all other primes ≤X to match the common site. Choose positive distinct solutions x,y beyond the bank in successive intervals of width ∏_(p≤X)p. They can be chosen of size exp(O(X)); they have the parity of the common site, and all branches get the same appended gaps. A prime above X contributes branch-dependently only if it divides a nonzero difference of x or y from one of the finitely many candidate sites. Each such difference has log size O(X). Therefore the sum of 1/p over the tail primes that can affect a branch is O_bank(1/log X), using 1/p≤log p/(X log X). Every relative local log contribution between branches at those primes is O(1/p). This makes the uncontrolled tail uniformly arbitrarily small while keeping all the earlier prescribed coefficients and the full future difference array.

The arity distinction is literal: one shared site changes only linear terms above the bank diameter. Two allow pair interactions of either sign while excluding cubic interactions at every prime. This separates the analytic structure of the sieve from the identical difference read.
