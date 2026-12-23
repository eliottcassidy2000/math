# Optimal arbitrary-erasure budget inside the round-robin derivative family

Ordered session 202/223 · directory 000161-shallow-functions-sums-of-products (manifest-only scope). Independent extension of 160 from pairwise resilience to an exact many-chart optimum.

Let m=2k−1≥3, k power of two, and use round-robin matching charts M_a on {∞}∪Z_m as in 160. For a nonempty retained set B of shifts, put g=gcd(m,{a−a₀:a∈B}). Then the union has exactly (g+1)/2 components. The ordinary reflections generate translations by all twice-differences and hence the residue classes mod g. All centers coincide modulo g, reflection pairs the remaining classes, and the common center class is joined to ∞. This is the same orbit argument as the two-chart law and includes a singleton chart (g=m, c=k). Thus recovery iff g=1, equivalently B is not contained in a single residue class modulo any prime dividing m.

Let q be the least prime divisor of m, and choose s distinct charts, 1≤s≤m. To tolerate e arbitrary erasures of charts with at least one surviving, one must have s−e>ceil(s/q), by pigeonhole modulo q. This is sufficient by choosing consecutive shifts a=0,...,s−1, since for each p|m the largest residue-class intersection has size ceil(s/p)≤ceil(s/q). Therefore the exact minimum bank size is
s_min=ceil(q(e+1)/(q−1)),
provided s_min≤m; otherwise the requested robustness is impossible in this family. Equivalently the full m-chart bank tolerates m−m/q−1 erasures, not merely the q−2 erasures of the pairwise-good subbank.

For m=15, q=3, the exact minimum for e=0,1,2,3,4,5,6,7,8,9 is 2,3,5,6,8,9,11,12,14,15. All fifteen charts tolerate nine erasures (six survive). At m=31 prime the formula is e+2 for 0≤e≤29. For the user's 3→5 motif, compare m with q=3 vs q=5: asymptotic cost per erasure 3/2 vs 5/4, an exact prime-divisor tariff. The latter has the old 4/3 linear-stretch theme nearby: for q= 3,5 the survival fractions are 2/3,4/5, while a hypothetical q=4 would give 3/4 but is not a prime divisor of an odd m.

This turns the prior Euler reading-budget question into a named geometric chart-erasure analogue, combining CRT sign consistency, Petersen matching clocks, and tournament derivative fibres. It is an optimum within the specified mathematical family, not over all possible observation protocols.