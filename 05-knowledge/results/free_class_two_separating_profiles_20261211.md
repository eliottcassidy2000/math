# A sharp degree staircase for detecting a free class-two field layer

**Proved.** Let \(p\) be odd, \(h\ge2\), and \(G\) be the free exponent-\(p\), class-two group on \(h\) generators. Put \(z=\binom h2\). For \(m\ge1\) profiles on the split \(G\)-chart, the least possible maximum difference degree with **trivial common translation stabilizer** is
\[
 \begin{array}{c|c}
 m\ge z & 2\\
 \lceil z/(h+1)\rceil\le m<z &3\\
 1\le m<\lceil z/(h+1)\rceil &4 .
 \end{array}
\]
The middle or last range can be empty. This is the free class-two counterpart of the [abelian mark/depth threshold](habiro_profile_separating_depth_20261211.md); it includes the known degree-two \(h=2\) Heisenberg example. It does not assert analytic realization.

## Weighted coordinates and the sharp central obstruction

In symmetric coordinates write \(G=\mathbb F_p^h\oplus\bigwedge^2\mathbb F_p^h\), with product \((x,c)(y,d)=(x+y,c+d+x\wedge y/2)\). Horizontals \(x_i\) have difference weight 1 and central coordinates \(c_{ij}\) weight 2. The basis of reduced monomials with weighted degree at most \(D\) gives the degree-\(D\) profile space. For inclusion, each translation replaces \(x_i\) by \(x_i+\) a constant, and \(c_{ij}\) by \(c_{ij}+\) a horizontal affine-linear function, so taking a difference lowers weight. Equality follows from the dimensions in [Jennings's theorem](https://doi.org/10.1090/S0002-9947-1941-0004626-6), since there are \(h\) weight-one and \(z\) weight-two group basis elements and no others in the dimension filtration. The same reasoning is used in the [arithmetic Heisenberg realization](habiro_nonabelian_split_tower_heisenberg_realization_20261211.md).

In degree below two, the whole center is invisible. In degree two, a central translation changes each profile by a constant, so \(m\) marks detect at most \(m\) independent central directions. In degree three, central dependence is linear with coefficients in the \((h+1)\)-dimensional space of affine-linear horizontal functions. Thus the map from the center to all profile differences has rank at most \(m(h+1)\). A nonzero kernel already prevents full-layer detection, regardless of what the horizontal terms do. These arguments prove the stated lower bounds, including the separation between the degree-two and degree-three mark budgets.

## Three explicit banks attain the thresholds

1. In degree two take every central coordinate \(c_{ij}\). Any nonzero horizontal translation \(a\) changes some coordinate by a nonconstant multiple of \(a_i x_j-a_j x_i\); any remaining nonzero central translation changes a constant. Thus \(z\) actual marks suffice.
2. In degree three partition the \(z\) center labels into at most \(m\) blocks of size at most \(h+1\). In each block assign distinct multipliers from \(1,x_1,\ldots,x_h\), arranging that every \(x_i\) occurs somewhere, and take the sum of central coordinates times their multipliers as the block's profile. The nonempty middle range has \(h\ge3\), hence \(z\ge h\), so such an assignment is possible. A nonzero horizontal translation changes some coefficient of a central variable in these profiles, which no pure horizontal or central-shift term can cancel. With horizontal shift zero, the affine-linear multipliers in each block are independent, and separate all center translations.
3. In degree four one profile suffices:
\[
                         F(x,c)=\sum_{i<j}c_{ij}x_ix_j .
\]
For a nonzero horizontal translation \(a\), some coefficient of a central variable changes by the nonzero polynomial \(a_i x_j+a_j x_i+a_i a_j\). With no horizontal translation, the distinct monomials \(x_i x_j\) detect all nonzero center translations. Thus this one profile sees the whole field.

The [finite replay](../../04-computation/experiments/free_class_two_separating_profiles_20261211.js) verifies the exhibited profile banks on the ranks two, three and four ternary groups using exact translations. No sparsity assumption about which translations occur is needed for the proofs.

On a split arithmetic chart where the inherited fixed-character realization applies, each constructed profile can be chosen at a single split prime without compensation: sums of all reduced monomials vanish except at the top weight \((p-1)(h+2z)>4\), so these profiles have zero reciprocity sum. Triviality of the common stabilizer then makes the entire finite field layer necessary for their simultaneous realization. This does not turn the arithmetic test into a geometric vanishing statement.
