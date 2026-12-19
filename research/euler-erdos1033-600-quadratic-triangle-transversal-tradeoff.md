# A quadratic book tradeoff from the low-degree triangle transversal

This strengthens [the compensated variance bound](euler-erdos1033-600-balanced-variance-tradeoff.md). Keep its notation: m=(1/4+u)n² with u>0, every triangle has degree sum at most (3/2−3x)n with x>0, and b is the maximum book size. Let a=2x+2√(x²+u). Then
```
 b/n ≥ 1/6 + [x²+4ux+4u²] / [3(1/2−x)(1−a)].
```
In particular b/n > 1/6 + x²/[3(1/2−x)(1−4x)]. This replaces the cubic correction by a quadratic one. At maximum triangle degree sum ≤1.464n the correction exceeds 0.0001033.

**Proof.** Write L for the vertices of degree ≤(1/2−x)n and r=|L|/n. The previous argument gives r≥a>4x and, for normalized degree deviations,
```
 V ≥ r x² + (r x+2u)²/(1−r).
```
Now use the same marked set a second time, on the triangle count t. Every triangle meets L, so
```
 t ≤ Σ_{v∈L} #triangles through v
   = (1/2) Σ_{v∈L} Σ_{w∈N(v)} |N(v)∩N(w)|
   ≤ (b/2) r(1/2−x)n².
```
The earlier bound used t≤bm/3, which did not mark where a triangle is allowed to land. By [Bollobás–Nikiforov (8)](https://arxiv.org/pdf/math/0405080), (6b−n)t≥b n³(V+u), and the left coefficient is positive. Canceling b and substituting yields a correction to b/n of at least (V+u)/[3r(1/2−x)]. Expand the lower bound
```
 (V+u)/r ≥ (x²+4ux+4u²/r)/(1−r)+u/r
           ≥ (x²+4ux+4u²)/(1−a).
```
The final inequality uses r<1 and r≥a. In particular the lower bound using x² alone and r>4x is strict. No small-book construction below Mantel is excluded by this argument.
