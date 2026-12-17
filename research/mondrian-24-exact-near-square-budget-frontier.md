# Exact near-square frontier for the Mondrian 24-piece pattern

Use the primitive 16,128 × 6,600 coordinate system in the [complete affine-ratio audit](mondrian-24-affine-shape-collision-spectrum.md). For horizontal and vertical integer scales s,t, set K=672·275=184800, P=st, d=|672s−275t| and m=min(672s,275t). Exclude square canvases (d=0), retain the requirement of nonsquare, pairwise noncongruent tiles, and measure shape error as longer side/shorter side−1=d/m. We always have KP=m(m+d).

**Theorem.** For any integer budget B≥43,225 on P, the optimal error is 1/m for the last affordable member of the following interleaved sequence (k≥0):
  
    A_k=(133+275k, 325+672k), m=89375+184800k;
    B_k=(142+275k, 347+672k), m=95424+184800k.

The order in the display is A₀,B₀,A₁,B₁,…, and each is a strict improvement over the preceding listed point. In particular, below the least square multiplier 184,800, the best nonsquare canvas is attained at (142,347), multiplier **49,274**, with aspect ratio **95,425/95,424**. Its integer dimensions are **2,290,176 × 2,290,200**. This is a frontier for the single given layout, not for other 24-piece patterns.

**Proof.** These are all positive solutions of d=1: (133,325) and (142,347) are the least positive representatives of the two signs, and the solution step is (275,672). Every one is legal: on the exact forbidden ratio list, the smallest |672a−275b| over reduced ratios a/b is 2, attained at 9/22. The tuple with d=1 is primitive. To replay the wall check, append
```python
assert min(abs(672*r.numerator-275*r.denominator) for r in walls) == 2
```
to the companion audit.

Suppose a budget lies between successive d=1 records, whose short-side marks are m₀<m₁. A candidate with d≥2 can beat 1/m₀ only if d·m₀ < m ≤ √(K P) < √(m₁(m₁+1)). For every interval but B₀→A₁ we have m₁+1≤2m₀, which proves the claim there. Indeed each A→B gap adds 6049, while B→next A adds 178751 and m₀≥280224 once k≥1. In the exceptional interval, m₁+1=274176<3·95424, excluding d≥3. With d=2, the two least positive solutions are (266,650) and (9,22), and one adds (275,672) within each sign. Below A₁, the only positive solutions are (266,650), (9,22), and (284,694). The first is double A₀ and worse than B₀, the second lies on the forbidden ratio 9/22, and the third is double B₀ and ties it at greater cost. This proves the optimum for every stated budget.

As B grows, the largest affordable d=1 short-side mark differs from √(KB) by O(1), since consecutive such marks have bounded differences. Thus the exact frontier is 1/√(184800B)+O(1/B). The integral absolute side difference 24 proved from the primitive gcd is only the first layer; this argument also optimizes relative aspect distortion against area and rules out competitors on every sufficiently large budget.
