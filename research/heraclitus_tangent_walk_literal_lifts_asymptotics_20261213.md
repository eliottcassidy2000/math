# Literal lifts of shortest saturated topology walks have a 3/2 singularity

The [tangent-number correspondence](https://github.com/eliottcassidy2000/abstract-structures/blob/13f21c26a8ae56b293339737fc0f5a8200e32c44/tournament-topology/saturated-refinement-history-generating-functions.md) counts shortest **saturated cover-by-cover topology walks** on 3k spine vertices. Here we count their marked single-chord lifts. These are not blue/black complement-line walks. After the common time factorial is removed, the topology count has a tangent pole, whereas the literal count has a 3/2 singularity with an exact coefficient asymptotic.

Let L_k be the number of literal shortest saturated histories on 3k vertices and a_k=L_k/(2k−1)!. Their k triples are the leaves of a full binary merge tree. A final split into blocks of 3i and 3j vertices has 9ij−1 allowed chords for the last merge (all cross pairs but the single spine arc), and the earlier histories interleave. Thus
```
a_1=1,   (2k−1)a_k=Σ_(i+j=k) (9ij−1)a_i a_j   (k≥2).
```
Writing f(x)=Σ a_k x^k and D=x d/dx gives
```
2 Df−f = 9(Df)²−f²+x.
```

## Dominant singularity and exact coefficient scale

Let ρ be the radius of f and F=f(ρ). Then 1/36≤ρ≤1−√(8/9), and
```
ρ+F−F²=1/9.
```
Define κ=9ρ+1−2F. The coefficient asymptotic is
```
L_k ~ (√κ/(18√π)) · (2k−1)! · ρ^(−k) · k^(−5/2).
```
For orientation, numerical ODE integration gives ρ≈0.05108 and κ≈1.33143; these decimals are not needed for the proof. In particular, relative to the tangent count T_(2k−1), the mean number of literal lifts of a uniformly chosen shortest topology history is asymptotic to
```
(√κ/(36√π)) · (π²/(4ρ))^k · k^(−5/2).
```
The exponential base in this last expression is about 48.3.

**Proof.** Let y=Df. The coefficient recursion gives k a_k≤9 Σ_(i+j=k)(i a_i)(j a_j) and thus the Catalan majorant 9^(k−1)Cat_(k−1) for k a_k, proving the positive lower radius bound. The radius is finite, for instance by retaining i=1 and j=1 terms in the recurrence for k≥3. All coefficients are positive. On 0<x<ρ the branch starts at y=0 and satisfies
```
(1−9y)² = Q(x) := 1−9(x+f−f²).
```
It cannot first attain y=1/9 strictly before ρ: at that point f≤y by positivity, and differentiation gives Q'(x)=−9[1+(1−2f)y/x]<0, whereas the derivative of the square would be zero. Thus y<1/9 throughout and the series for both y and f converge absolutely at ρ. If y(ρ)<1/9 the chosen ODE branch extends analytically there, contrary to Pringsheim's theorem. So y(ρ)=1/9 and Q(ρ)=0. The upper bound on ρ follows from x≤f(x)≤1/9 and x+f−f²≥2x−x².

There is no other singularity on the convergence circle: for |x|=ρ and x≠ρ the first two strictly positive coefficients of y already ensure |y(x)|<y(ρ), so the discriminant is nonzero. Local analytic existence for the ODE extends f across each such point. Near ρ use t=√Q as parameter. Since y=(1−t)/9, the equations
```
dx/dt = −2t/[9+(1−2f)(1−t)/x],
df/dt = [(1−t)/(9x)] dx/dt
```
are analytic at t=0 with x=ρ, f=F, and x(t) has a nondegenerate quadratic turning point. This provides a slit-neighborhood Puiseux expansion. On the original branch, putting z=1−x/ρ, one has t=√κ·z^(1/2)+O(z), and integrating f'=y/x gives
```
f(x)=F−z/9+(2√κ/27) z^(3/2)+O(z²).
```
The expansion is analytic in √z, so the first nonanalytic term gives the coefficient asymptotic by [Flajolet–Sedgewick's transfer theorem](https://ac.cs.princeton.edu/online/slides/AC06-SA.pdf). Here Γ(−3/2)=4√π/3. Finally the two nearest tangent poles ±π/2 give T_(2k−1)/(2k−1)! ~ 2(2/π)^(2k); division gives the average lift formula.

The factorial times the tangent count records only the chronological order of mergers; the different singularity of the marked count comes from the size-dependent kernel 9ij−1. This result treats only multiples of three and the shortest saturated length.

## The final merge looks different under the two sampling laws

Choose a shortest saturated history uniformly, either before or after literal lifting, and let I_k be the smaller number of initial triples at its final merge. In the unweighted topology model the ordered split divided by k tends to uniform on [0,1]: the normalized tangent coefficients are asymptotically a pure geometric sequence, so all interior splits have asymptotically equal weight, and the boundary strips have vanishing mass as their relative widths shrink.

For uniform literal histories, the smaller side has a limiting distribution on the **positive integers**:
```
Pr(I_k=i) → 9 i a_i ρ^i  (i fixed),
E I_k ~ (√κ/√π) √k.
```
For i<k/2 its probability is 2(9i(k−i)−1)a_i a_(k−i)/[(2k−1)a_k], with half that formula in the tied case. The fixed-i limit follows from the coefficient asymptotic. Its masses sum to 9 Df(ρ)=1 and have an i^(−3/2) tail in the mass function. For the expectation, write C=√κ/(18√π). At i/k=u bounded away from zero the probability is asymptotic to 9C k^(−3/2)[u(1−u)]^(−3/2). The uniform bound O(i^(−3/2)) on i≤k/2 controls the initial εk terms in the scaled expectation by O(√ε). The remaining Riemann sum gives 9C√k times ∫₀^(1/2)u^(−1/2)(1−u)^(−3/2)du=2·9C√k. Thus a typical topology split is macroscopic, whereas a typical literal lift ends by attaching a tight-sized block, even though rare bigger attachments make the mean grow as √k.
