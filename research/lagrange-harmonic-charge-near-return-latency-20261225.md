# Harmonic charging sharpens the Collatz near-return bottleneck

The [record-denominator bottleneck](https://github.com/eliottcassidy2000/math/commit/2fec52bcda8bb1e1475d18918ac946b6ca32c425) assigns one small point to each fast literal first return. Instead charge the whole small-point part of the exact additive multiplier; this saves one factor B up to a logarithm in both endpoint models.

Let B be a positive shortcut-time budget, and let g>0 be a lower bound for |k log 3−l log 2| over 1≤l≤B and 0≤k≤l. Consider any family of positive orbit segments with pairwise distinct endpoints, lengths 1..B, and |log(y/x)|≤g/2. Then its cardinality is
```
O((B/g) log(2+B/g))                 for distinct endpoints;
O((1/g) log(2+B/g))                 for literal first returns to a fixed set.
```
In the second line assume distinct sources in that set as well. No polynomial shape, distribution, or convergence premise is needed for these two bounds.

**Charge.** The log correction at each odd departure from z is log(1+1/(3z)), nonnegative and at most 1/(3z), and its sum is the exact log endpoint ratio minus the affine log slope. The near-return hypothesis forces the slope to be negative, and the sum is at least g/2. Put M=ceil(4B/(3g)). Departures above M contribute no more than B/(3M)≤g/4, so each segment spends at least g/4 from points ≤M.

**Multiplicity.** If a point z is not periodic, each segment uses it at most once and there are at most B possible final endpoints from z. If z has least period p, at most min(B,p) endpoints can occur, and each segment has at most ceil(B/p) usable occurrences of z. Their product is at most 2B, including p>B. Thus the whole family draws at most 2B times the harmonic reservoir Σ_(z≤M)1/(3z). For literal first returns, pre-endpoint sites of different macros are disjoint by determinism and distinct endpoints. A single such segment does not repeat a pre-endpoint point either: a repeated point would put the trajectory on a cycle, yielding an earlier hit of the same terminal site (or an earlier return to the source). Hence the reservoir is charged at most once. Dividing by g/4 proves both bounds.

**Record scales.** The cited record-determinant argument supplies infinitely many B with g at least a fixed positive constant over B. On these scales the two bounds become O(B² log B) and O(B log B). An injective polynomial chart with fixed net counter translation and regular box side H has |log(y/x)|=O(1/H) and Θ(H²) distinct endpoints. In the ordinary model take H comparable to B(log B)^a for any fixed a>1/2. Only O((log B)^(1−2a)) of configurations can be fast, so almost all require more than a constant times H/(log H)^a on those scales. For a first-return chart choose H a sufficiently large fixed multiple of B, giving a linear lower bound along the record scales with exceptional fraction O(log H/H). A sparse guarded box uses its actual number of distinct endpoint addresses instead of Θ(H²).

The result neither excludes slower compilers nor establishes any unconditional Collatz convergence statement. It gives no bounds between record scales unless the corresponding slope separation is supplied.
