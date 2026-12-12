# Only lengths 2 mod 4 survive in the pure-cycle part of Hamilton bias

The [quartic calculation](hadamard_balanced_tournament_hamilton_quartic_response_20261212.md) cancels the closed four-cycle term. In the natural quotient-graph expansion this happens at every pure cycle of length divisible by 4. A pure cycle of length 2m≡2 mod 4 instead contributes −tr(A^(2m))/m. The entire pure-cycle factor has a simple determinant:
```
         sqrt(det(I−z²A²) / det(I+z²A²)).
```
This concerns the coefficient numerators for the normalized expected Hamilton-path polynomial, with the usual falling-factorial division at each degree. It is **not** the whole expectation: connected contractions with repeated edges and branching vertices supply a second factor.

## Counting the coefficient once

Write the orientation probabilities as (1+t a_ij)/2 with A real skew. Expand the path product on a uniformly random vertex order. Reversing any selected odd-length run cancels it. The surviving shape is a list of positive even run lengths, total k, with m_j runs of length j and r=Σm_j. Their placements number (r!/∏m_j!) binom(n−k,r); averaging over distinct labels for the k+r selected vertices divides by (n)_(k+r). Thus the coefficient times (n)_k is the distinct-label evaluation with weights 1/∏m_j!, or equivalently ordered run lists with weight 1/r!.

Use set-partition inclusion–exclusion to remove the distinct-label requirement. In a quotient graph that is a pure closed cycle, every internal run vertex is already of degree two and cannot be identified with anything else. The only possible identifications pair the 2r endpoints of the runs, each with Möbius sign −1. There are 2^(r−1)(r−1)! endpoint pairings connecting r labeled runs into one cycle: choose cyclic order and traversal directions up to simultaneous reversal. This count includes r=1 and the doubled-edge 2-cycle. Traversing a run backwards creates no sign because every run has even length. Allowing all ordered positive compositions of m into r half-lengths therefore gives the scalar multiplier
```
  Σ_(r=1)^m (−1)^r 2^(r−1)/r · binom(m−1,r−1)
      = [(-1)^m−1]/(2m)
```
on tr(A^(2m)). In particular tr(A⁴) vanishes, tr(A²) has coefficient −1, and tr(A⁶) has coefficient −1/3.

The combinatorial factors separate over connected quotient components: a connected run lies wholly in one quotient component, partitions use separate blocks in separate components, and unrestricted label sums multiply. The ordered-run factorial then exponentiates the connected sum. Therefore all pure-cycle components contribute the exponential of −Σ_(m odd) tr(A^(2m)) z^(2m)/m. The logarithm series gives the stated determinant ratio. This argument holds as a formal series, using coefficients only through the physical length n−1.

For a real skew matrix its nonzero eigenvalues pair as ±iλ, and the factor is ∏(1+λ²z²)/(1−λ²z²) over these pairs. Its coefficients are nonnegative. The remaining branching quotient components can have either sign, as the overlapping-triangle fourth-order example shows. Thus the exact spectral part is positive, but retaining eigenvalues alone cannot in general justify a global monotonicity claim. This gives a literal mod-four structural rule for the tournament comparison, not a Hamilton spectrum completion.
