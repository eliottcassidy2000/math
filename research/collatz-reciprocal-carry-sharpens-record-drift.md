# Reciprocal summation sharpens the necessary Collatz drift exponent

Combine the [uniform logarithmic thin-orbit bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) with **multiplicative** carry, instead of bounding additive carry by horizon length and bootstrapping it as in the [one-twentieth estimate](https://github.com/eliottcassidy2000/math/blob/30619e455714c01ff460fdbc24e3d4457057a6f9/research/collatz-survivor-drift-bootstrap-one-twentieth.md). Reciprocal-product bounds themselves have prior art, including [On Bounds for Reciprocal Sums and Residues in Collatz Orbits](https://hexagonmath.org/2611.00033v1). The transfer here keeps the thin-orbit logarithmic correction and does not assume nonnegative drift.

Use shortcut Collatz and write x_i=T^i(n), h_i for the odd count before time i, and d_i=h_i log₂3−i. Put α=log₃2, H=H₂(α), κ=log₃(α/(1−α)), and β=κ/H−3/2. The cited orbit-count bound says a nonrepeating positive orbit segment contains at most

    C X^H (log X)^β log log X

vertices at most X, with an absolute constant (for large X). Summing over bands [2^jY,2^(j+1)Y) shows that the reciprocals of its vertices at least Y have total

    O(Y^(H−1) (log Y)^β log log Y).

Indeed the geometric factor 2^(−j(1−H)) absorbs the log-ratios; the estimate is uniform in the orbit segment. In particular its total reciprocal sum is bounded by an absolute constant, accounting separately for the finitely many small integers. There is no assumption that the vertices are monotone in time.

The exact identity is

    x_i / (n·2^d_i) = ∏_(j<i, x_j odd) (1 + 1/(3x_j)).

It follows by factoring the odd shortcut, while an even shortcut contributes no factor. Thus every nonrepeating segment has height bounded by C' n·2^d_i, with an absolute C'. For a no-drop segment at n, the carry log is moreover O(n^(H−1)(log n)^β log log n), slightly improving the power in the [local carry taper](https://github.com/eliottcassidy2000/math/blob/2ff3263259fbb1de42df2688b7464ca3c7bd6ded/research/collatz-local-orbit-sparsity-and-height-tapered-carry.md) on this particular initial window [n,∞); it does not replace that result for arbitrary translated windows.

## A stronger record bound

For N+1 distinct vertices define X=max_{i≤N}x_i. Then N+1≤C X^H(log X)^β log log X. Inverting gives

    X ≥ c N^(1/H) (log N)^(−β/H) (log log N)^(−1/H).

For example, insert the right-hand expression without c into the counting bound: its H-th power is N(log N)^(−β)(log log N)^(−1), and its own logarithm is asymptotic to (log N)/H. Multiplying by a sufficiently small absolute c makes the bound less than N+1; monotonicity for large arguments gives the claim. Combining with the product bound yields

    max_{i≤N} d_i ≥ (1/H) log₂ N
                     − (β/H) log₂ log N
                     − (1/H) log₂ log log N − log₂ n − O(1).

Here 1/H=1.0526808586…, rather than 1/H−1=0.0526808586… produced by spending a full factor N on carry. The bound applies to **every** nonrepeating orbit segment, not only one surviving the first coefficient crossing. For a positive seed with no contracting prefix, repetition is impossible: a positive cycle has block multiplier less than 1 by the affine fixed-point identity, and iterating it would eventually give a contracting prefix. Hence the claim applies to this particular class at every large horizon.

There is also an unconditional asymptotic distinction: any nonperiodic forward positive orbit is nonrepeating and tends to infinity, the carry product converges to a finite positive constant, and d_i tends to +∞, not just along records. This is necessary for escape, not a proof that escape cannot occur. The same summation shows the fresh carry from any suffix staying above Y is the small bound above, irrespective of how long the suffix lasts.
