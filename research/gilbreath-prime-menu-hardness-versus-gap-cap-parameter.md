# Prime-menu hardness cannot survive an arbitrarily small cap

The [polynomial-span SAT compiler](https://github.com/eliottcassidy2000/math/blob/571124b78be3ca54099a193862b7dda8d4d04a17/research/gilbreath-prime-wheel-three-hole-np-hardness-polynomial-span.md) concerns independent paired offset choices with no upper bound on the largest gap. The [inverse Jacobsthal reduction for capped prime runs](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md) gives an exact restriction on any attempt to add small gap caps to that compiler.

Assume sites and mandatory positions are labeled by distinct integer offsets, so an assignment selects exactly n distinct vertices. An assignment must be admissible and may use at most b gaps larger than H. For any wheel P(y) with Jacobsthal gap J(y)>H, let C_y(H) be the maximum cardinality of a wheel component after breaking at all gaps >H. Then a necessary condition for a YES instance is
```
n ≤ (b+1) C_y(H).
```
This is because one common CRT translation makes every chosen offset a reduced residue on that wheel. Cutting the ordered selection at its paid gaps gives at most b+1 chains. Skipped residues cannot allow a chain to cross a wheel break. The same condition holds for actual prime runs above all wheel primes and remains necessary with any extra condition on Gilbreath differences. This is a cardinality obstruction, not an estimate on the apex.

Using the [Ford–Green–Konyagin–Maynard–Tao covering theorem](https://arxiv.org/abs/1412.5029), take (y\asymp H\log_2 H/(\log H\log_3 H)) with a sufficiently large multiplicative constant. Then C_y(H)≤φ(P(y))≤exp(O(y)), and
```
log(n/(b+1)) ≪ H log_2 H / (log H · log_3 H).
```
For fixed b, the asymptotic inverse says every sufficiently large YES instance requires
```
H ≫ log n · log_2 n · log_4 n / log_3 n.
```
This is an obstruction to a small-gap hardness compiler even if its span is unary or polynomial. A compiler claiming YES instances with arbitrarily many selected vertices and caps asymptotically smaller than this scale cannot be correct. The condition allows polynomial caps; it does not exclude the existing polynomial-span hardness theorem.

## Exact parameterized decision and an early rejection certificate

The independent binary-menu problem with a cap H and budget b is fixed-parameter tractable in (H,b). Compute a finite C_y(H) (for example y=H+1 already works, since 2,...,H+1 have a small prime factor), and reject immediately if the cardinality inequality fails. Otherwise there are at most (b+1)C_y(H) binary sites to enumerate. For each choice, sort distinct selected offsets; check the cap budget and other given local rules; then test all primes at most n for admissibility. If an instance is not required to select all n sites, the count bound limits the number selected rather than the number supplied, so that different optimization problem does not follow from this enumeration. The result concerns existence of an admissible choice, not prime realization.

For finite data this provides a compact explanation of the branching architecture: the [one paid gap-12 case](https://github.com/eliottcassidy2000/math/blob/a372fcd177605d5289e52ef9b1427015e6556439/research/fermat-gilbreath-one-gap-twelve-exact-eighty-two.md) needs overlapping windows to achieve a sharp certificate; using two separate C_y(H) bounds is valid but may overcount. The length ceilings and [sparse end guards](https://github.com/eliottcassidy2000/math/blob/1d4e47954c8306da09b3bba919c5153eacea99b2/research/gilbreath-cap14-minimum-cardinality-composite-guards.md) also price distinct tasks: no graph-size hardness argument improves either bound without specifying the actual cap and the named offsets.

## Connection to Erdős #929

The least wheel cutoff offering this kind of finite cardinality test is exactly S(H): a break is a covered block of H integers. A stronger lower bound on the *covering length* improves the cap obstruction. A stronger upper bound on the covering length does the opposite for this certificate, and neither supplies a tuple of actual primes. This is why proving polynomial-span hardness, optimizing periodic wheel guards, and finding long consecutive-prime runs must remain separate steps.
