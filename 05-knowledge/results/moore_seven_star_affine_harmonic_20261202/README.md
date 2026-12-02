# The seven-star repair as an affine harmonic cochain problem

This extends the [marked child certificates](../moore_marked_child_51_and_least_growth_address_20261202/README.md) and [harmonic projector for a complete branch board](../moore_harmonic_cochain_tomography_20261202/README.md). Here the operator acts directly on the projective repair, before a complete board exists. As in Chloe van der Vlugt's [harmonic cochain model](https://what-social-construct.github.io/homotopical-encrypt/paper-1.pdf), harmonic dimension and selecting the actual integral cochain are different tasks.

Keep the root \(L\) and marked parent \(B_0\) fixed. Require exact transport from the marked degree-57 child to all old centers. If exactly seven old stars are edited, the support-seven equality case says the reopened slopes are \(a=v+\lambda t\), \(t\in\mathbb F_7\), with unique surplus for the child's spread at \(v\). Throughout the main result also require those seven reopened centers to be saturated. The unsaturated problem and frozen degree 52 remain separate.

## The 126-dimensional linear space

In the projective coordinates of the seed put \(K=\mathbb F_7[i]\), \(i^2=-1\), \(U=\{w:N(w)=1\}\). A candidate recipient row is an indicator \(f(t,b)\) on the \(7\cdot49=343\) candidate graph lines. With \(vw\) removed from the normalized vertical coordinate, the row is a spread together with \(L\) exactly when
\[
Df(w,y)=\sum_{t\in\mathbb F_7}f(t,y-\lambda tw)=1\quad(w\in U,\ y\in K).
\]
The equation incorporates the requirement that the 49 lines fill the points off \(L\). It does not check transport from the marked child, or transport among different recipient rows.

The cellular model has one vertex, 343 oriented loop edges and 392 two-cells. Attach each slice-point cell along the positive seven-edge word \((t,y-\lambda tw)\) in a fixed \(t\)-order. Thus \(d^0=0,\ d^1=D\), and the harmonic one-cochains are \(\ker D\) for the standard metrics. Fourier-transform the \(K\) coordinate on both sides. At frequency zero the block consists of eight identical all-ones rows, with its one nonzero squared singular value \(56\). At each nonzero frequency \(\xi\) the rows are the length-seven Fourier rows at frequencies \(\operatorname{Tr}(\xi\lambda w)\) for \(w\in U\). Distinct rows are orthogonal and have squared norm seven. The two projection types have multiplicities \((2,2,2,2)\) and \((2,2,2,1,1)\), each for 24 frequencies, by direct field calculation (absorbing \(\lambda\) by reindexing \(\xi\)). Consequently
\[
\operatorname{spec}(D^*D)=56^{[1]},14^{[168]},7^{[48]},0^{[126]}.
\]
Its rank is 217 and the real affine solution space is \(\tfrac17\mathbf1+\ker D\). The existence of a large harmonic space does not show the existence of a joint Boolean repartition.

## Six-bin minimum for a nontrivial saturated row

Write \(B_t=\{b:f(t,b)=1\}\). By taking power sums in each of the eight slices for exponents 0 through 7, then extracting leading coefficients in \(w\), we obtain \(\sum_t |B_t|(v+\lambda t)^k=0\) in \(K\). A Vandermonde system on the seven distinct slopes shows that each \(|B_t|\) is a multiple of seven.

At nonzero frequency \(\xi\) the Fourier vector \(c_t=\widehat{\mathbf1_{B_t}}(\xi)\) vanishes after Fourier transform on the four or five distinct projected frequencies. If \(c\) is nonzero its support has at least one more site than the number of zeros there (the prime Fourier uncertainty principle). This finite case can be checked without a general theorem: every nonempty square minor of the order-seven DFT is nonzero modulo 29 when the seventh root is sent to \(7\in\mathbb F_{29}\), so no such minor vanishes over \(\mathbb C\). The row with only constant Fourier terms uses all 49 intercepts from one bin. Thus no genuinely changed row uses at most four bins, since its own original center line must be retained.

If exactly five bins occur, at least one intercept set has size seven. For each projective character direction having five projected frequencies, all coefficients must vanish. There are four such directions. The seven-point set consequently has a uniform projection in four directions; it must be a line. For completeness, any such point set can be transformed into a graph over \(\mathbb F_7\) using one of its uniform directions, with the other uniform directions simply transformed along with it. The audit checks all \(7^7\) graphs: the only ones having at least four uniform directions are the 49 affine lines.

For a frequency outside the annihilator of that intercept line, the line's coefficient vanishes. At these frequencies a supported vector can occupy at most four bins, so all other coefficients also vanish. All five intercept sets therefore consist of unions of parallel cosets of the same line. Quotient by that line. The occupied pairs \((t,z)\) now form a seven-point set in \(\mathbb F_7^2\), with four or five uniform directions inherited from \(U\). They must be a line by the same check, but a line uses one or seven \(t\)-values, not five. **Every altered saturated row uses at least six bins.**

## Edge budget and the equality test

The child's spread has six excess lines in the unique surplus bin \(v\), and every other reopened center must receive a distinct one of these from that bin. The total from bin \(v\) into any recipient row is a multiple of seven, and the center \(v\) retains its own line. Since the bin contains 49 lines, exactly seven go to each row. The original \(v\)-star thus releases \(49-7=42\) native parent edges. Any other altered recipient row uses at least six bins and retains at most 14 lines from its own bin, including its center line. Its star therefore releases at least \(49-14=35\) old parent edges. These counts are also computed from the rows: every future parent has exactly the same number of children as before, so lost and gained edges balance. The joint lower bound is
\[
\boxed{42+6\cdot35=252}.
\]
This is conditional on a saturated exact-seven-star solution; we do not know whether one exists. It is not a lower bound for the known 12-star unsaturated witness.

At equality, divide the transfer counts by seven. The donor column is all ones. Each of the other six rows has its diagonal entry 2, one zero off the diagonal and away from the donor column, and ones in the other five columns. Record the location of each zero as a fixed-point-free function on six indices. In any non-donor column the donor-row entry is exactly the number of those six zeros in the column (column sum seven). Since the donor row also uses at least six bins, the function must cover at least five indices. Its possible multiplicity profiles are a permutation, or one missing and one doubled image. The audit counts 265 and 3840 labelled tables respectively, before any actual intercept constraints. This replaces an unconstrained table search with 4105 finite count patterns in the equality case.

## The deletion-only minimum

Keep the root and parent fixed, and allow only deletion of original parent edges plus addition of the new edges incident to the child. In a degree-57 child's full spread, every surplus affine occurrence costs one distinct old parent-edge deletion. If the total surplus is at most five, the negative and positive multisets of slopes have equal first five moments by the same slice calculation as in the [prior certificate](../moore_marked_child_51_and_least_growth_address_20261202/README.md). Newton's identities then force the two multisets to coincide. After cancellation both are empty, which is excluded by the older [free-intercept exhaustive test](../berggren_sixth_moore_deletions_20261202/PACKING.md). Thus the known explicit six-delete construction is optimal **as an edge count in this deletion-only model**. It does not determine the minimum number of distinct stars that must change under arbitrary reassignment.

Run **node audit.js** for the conic-frequency, all-Fourier-minors, direction and table checks.
