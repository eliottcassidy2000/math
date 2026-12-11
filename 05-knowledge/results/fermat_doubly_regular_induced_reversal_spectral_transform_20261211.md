# Reversing a regular induced block in a doubly regular tournament

**Proved.** In a doubly regular tournament of order n, reverse all arrows of any regular induced k-vertex block U, leaving everything else fixed. The new tournament stays regular. Its full skew spectrum depends only on n and the skew spectrum of U, not on how U sits in the host. The exact transform is t ↦ n ± 2√(t(n−t)) for squared skew magnitudes, with the multiplicities below. When k(k−1)<n the transform can be inverted: the full spectrum after reversal determines k and the skew spectrum of U.

This extends the [triangle-reversal calculation](fermat_exchangeable_flip_seventh_trace_neither_extremum_20261211.md) to an arbitrary regular induced block, not just a module with uniform cross-arrows. It is an exact finite-matrix comparison, not a theorem about marked shtukas. For context on the signed conference identity see [Spectral Slater index of tournaments, §4](https://journals.uwyo.edu/index.php/ela/article/download/6407/5755/11309#page=6).

## Block transform

Let S=A−Aᵗ; double regularity says S²=J−nI and S1=0. Let W be the (k−1)-dimensional space of vectors supported on U whose coordinates sum to zero. A regular U has signed adjacency killing its constant vector, so its nonconstant part is exactly the compression K of S to W. Work in the ambient constant complement and write
```
S = [ K   H  ]          S' = [ −K   H  ].
    [−Hᵗ  Q  ]               [−Hᵗ  Q  ]
```
The edit preserves all outdegrees. From S²=−nI we get HHᵗ=nI+K² and KH+HQ=0. Hence the new centered skew square is
```
−(S')²−nI = [   0      2KH     ] .
             [ (2KH)ᵗ    0     ]
```
Its nonzero eigenvalues are the positive and negative singular values of 2KH. The squared singular values on W are the eigenvalues of
```
(2KH)(2KH)ᵗ = 4(−K²)(nI+K²).
```
Each t∈(0,n) of −K², counted with its multiplicity on W, therefore contributes one n+2√(t(n−t)) and one n−2√(t(n−t)) to the squared magnitudes on the ambient constant complement. All remaining squared magnitudes there equal n. A zero squared magnitude can occur on that complement if some t=n/2. The constant line itself is an additional zero outside the formula. Since the matrices are real skew, these squared magnitudes determine the signed skew spectrum. Regularity also gives ordinary adjacency spectrum: keep the trivial eigenvalue (n−1)/2 and map a nontrivial signed eigenvalue z to (−1+z)/2.

The Gram defect has rank twice the number of t strictly between 0 and n, and squared Frobenius norm 8 Σ t(n−t), with t counted on W. In particular an induced-block reversal is Gram preserving exactly when every t is 0 or n. For prime n, no proper block of size 1<k<n can satisfy this: Σt=k(k−1) would be divisible by n, a contradiction. The argument does not classify arbitrary multi-block or cross-seam flips.

## Recoverability and two examples

If k(k−1)<n then a nonzero t is at most k(k−1)/2<n/2 because nonzero skew singular values come in pairs. On that branch t(n−t) is strictly increasing. Each nontrivial upward shift therefore recovers t uniquely, and summing the recovered t gives k(k−1); known k then fixes the null multiplicities. This identifies the signature only *within the small-block regime*. Without that regime the expression itself folds t and n−t; no general inverse is asserted.

* Triangle: on W, t=3 twice. Exactly four values move, to n±√(12(n−3)), each twice.
* Regular five-block: it is the directed carousel of order five. Its two t values, each twice, are 5±2√5. Their shifted ambient squared magnitudes are n±2√((5±2√5)(n−5∓2√5)). In particular Paley(11) contains 22 such five-blocks. The exact calculation agrees for all sampled placements, including regular 3-, 5-, and 9-blocks in Paley orders 7, 11, 19.

Since every centered shift is paired with its negative, Σ t_i(t_i−n)²=n Σ(t_i−n)² for the *ambient* squared magnitudes t_i after any such edit. Thus every nontrivial induced-block reversal lies on the same side as the triangle reversal under the two-budget seventh-trace law: it decreases the expected trace. More generally, every odd clean trace can be computed from the branch transform without summing individual walks.

For an exact arithmetic check, enumerate subsets of sizes 3, 5, 7, 9 in the three Paley orders and retain those with zero signed row sum internally. Counts by size are (14,0,1) at n=7, (55,22,0,0) at n=11, and (285,342,0,209) at n=19. On up to fourteen representatives of every nonempty size/order cell, compute the centered full matrix C=J−nI−(S')² directly. Its odd power traces at exponents 1,3,5 vanish, and its even power traces at exponents 2j, j=1,2,3 are exactly twice 4^j times the j-th power trace of (−K²)(nI+K²), also if one includes the zero constant eigenvalue of the child in K.
