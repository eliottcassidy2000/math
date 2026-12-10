# Curvature bounds collisions on a fixed binomial-ratio level

December 10, 2026. The [ratio-three alphabet dictionary](collatz_global_amplitude_alphabet_binomial_ratio_three_pell_tetrahedral_20261210.md) gave O(sqrt(b)) possible collisions in row b, with several short gaps now [resolved individually](harmonic_collatz_phase_ratio_three_gap_four_elliptic_quotient_20261210.md). The following improves the bound on **all** gaps using graph geometry. For any fixed real ratio R>1, the number of integer pairs
    0≤i<j≤floor(b/2),     binom(b,j)=R binom(b,i)
is O_R(b^(1/3) log(2+b)). In particular the phase alphabet correction from its linear value is O(b^(1/3) log b), including gaps not classified arithmetically. The same geometric bound holds for ratios 2, 3, 4, 8, 9 and 27 without invoking their individual figurate-number equations.

## The collision graph is strictly concave

Use f(x)=−log Γ(x+1)−log Γ(b−x+1) on [0,b/2], and let d=j−i. The collision level has at most one i for each d, since f(x+d)−f(x) strictly decreases in x. We embed it in the real smooth graph x=x(d) solving f(x+d)−f(x)=log R. On its domain write y=x+d. The [polygamma series](https://dlmf.nist.gov/5.15.E1) and integral comparison give
    1/s ≤ ψ'(s) ≤ 1/s+1/s².
Hence −f''≥4/(b+2), f' vanishes at b/2, and the smallest endpoint difference for a gap d is at least 2d²/(b+2). Thus d≤sqrt((b+2) log R/2).

For all sufficiently large b and all d above a fixed constant depending on R, the collision has x≥b/3. Otherwise y<2b/5 by the gap bound, and the integral formula for f' gives f'(y)≥log((b−y+1)/(y+1))>0.3. The endpoint difference would then exceed log R for d>log(R)/0.3. Discarding the finitely many smaller integer gaps costs O_R(1). On the retained interval in d, the solution domain is connected: the maximum difference f(d)−f(0) and minimum difference f(b/2)−f(b/2−d) are both increasing in d, so their inequalities against log R cut out one interval. The implicit function extends to its relevant endpoints by continuity.

Within b/3≤x≤y≤b/2, comparison of the same series gives, for large b,
    0≤f'≤1,    4/(b+2)≤−f''≤7/b,    0≤f'''≤10/b².
For example f'≤log 2+3/b and f'''≤(x+1)^(−2)+2(x+1)^(−3). If A=f'(x), B=f'(y) and Δ=A−B>0, implicit differentiation gives
    x'=B/Δ,       x''=[f''(y)A²−f''(x)B²]/Δ³.
The ratio (−f'')/(f')² is increasing where f'>0, since its derivative has numerator 2(f'')²−f'f''' >0 by the displayed bounds. Thus x''<0, also at a possible endpoint B=0 directly from the formula. In particular three distinct points on this graph are never collinear.

## The curvature scale forces gaps between triples

We also have the sharp-enough bound |x''|=O_R(b/d³). Indeed Δ is bounded above and below by constant multiples of d/b. Moreover B≤log(R)/d, and A≤B+7d/b=O_R(1/d), since d²=O_R(b). The numerator of x'' is
    f''(y)(A²−B²)+(f''(y)−f''(x))B².
The first term is O_R(b^(−2)) by A²−B²=Δ(A+B); the second is O_R(1/(db²)) by the bound on f'''. Divide by Δ³.

Now work on a dyadic interval D≤d≤2D. Three integer graph points (d,x(d)) have a nonzero integer doubled area, hence absolute determinant at least one. On an interval of horizontal span ℓ, that determinant is at most O_R((b/D³)ℓ³): express it through the two consecutive secant slopes and use the bound on x''. Therefore every triple of consecutive lattice points spans at least a constant times D/b^(1/3). Group disjoint triples to bound the number of lattice points in this interval by O_R(1+b^(1/3)), independently of D. Summing over O(log(2+b)) gap intervals proves the theorem.

Strict concavity supplies a geometric constraint beyond the condition that a single gap has at most one collision. The remaining factor log b is from treating all scales separately; neither the argument nor the bound classifies the still-open larger-gap Diophantine equations.
