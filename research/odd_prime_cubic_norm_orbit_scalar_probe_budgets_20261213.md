# Cubic-norm midpoint orbits: exact scalar and flag probe budgets

This extends the [27-member ternary orbit](https://github.com/eliottcassidy2000/translations/blob/fde480db39df1401d99fda2e35434efe3e17434e/additive-seam/ternary-norm-27-indistinguishable-histograms.md) to every odd prime p and identifies the exact fixed scalar budget with one incorrect reply. The keys are that *all* projective read normals occur and that the unknown is a point of a three-dimensional parameter space, not an edited row of an otherwise known baseline.

## A full ternary-dimensional translation orbit over any odd prime

Let F=F_{p³}, N and Tr its norm and trace to F_p, and choose A∈F with Tr(A)=1. The row x has covector Q(x): y↦Tr(A x^p x^(p²) y). Translate x by a hidden b∈F. For the marked pair m±d, d≠0, its scalar label is
[
   4N(d)\operatorname{Tr}\bigl((1-A)(m+b)/d\bigr).
]
Indeed polarizing Q produces the two Frobenius terms (m/d)^p and (m/d)^(p²), and moving Frobenius across the trace gives coefficient A^p+A^(p²)=1−A. Since Tr(1)=3 is not 1 at odd p, that coefficient is nonzero. Reversing d leaves the label unchanged.

On each named affine line and each step class ±d all labels occur once: moving m by t d changes the trace by t Tr(1−A)=2t. Hence the p³ boards agree on all full scalar histograms on all affine flats. For a fixed difference b−b'≠0, the nonzero d with unchanged scalar label form (p²−1) choices, because d↦(b−b')/d permutes F*. Every changed displacement contributes two disjoint sets of p² zero midpoints. The exact pairwise zero-mask distance is (p−1)p⁴, including 162 for p=3. Thus the masks are all distinct. This is different from maximizing one distance in a one-dimensional subfamily: this construction equalizes all distances in the full orbit.

For any nonzero normal on b, choose d so that (1−A)/d is its trace-pairing representative (a nonzero overall scalar does not affect membership). Any affine offset is achievable by choosing m. Thus marked scalar probes give arbitrary linear functionals up to known nonzero scales and affine offsets, and marked zero/nonzero probes give exactly affine-hyperplane membership tests.

## Exact recovery budgets

- **No errors, scalar:** three, even with adaptivity. Three independent normals suffice; a tree of depth two has at most p² leaves.
- **No errors, flags:** 3(p−1), even with adaptivity. Test p−1 levels on each coordinate. For necessity, consider the path answering “not on the hyperplane” to every informative query (skip queries that are constant on the remaining candidates). At its end all but one point must lie on the queried hyperplanes, none of which contains the survivor. The product of their affine equations is supported at that one point. Reduce polynomial degrees in each variable using x^p=x; this never increases total degree. The unique reduced nonzero point indicator is a scalar times the product of the three expressions 1−(x_i−b_i)^(p−1), of degree 3(p−1). Uniqueness follows by repeated univariate root counting. Thus at least 3(p−1) factors were queried.
- **One wrong scalar reply, fixed probes:** exactly **five for p≥5, six for p=3**. With m scalar probes and one arbitrary wrong symbol, the response code needs distance at least three. Puncturing two coordinates gives the universal lower bound m≥5. For p≥5 choose five distinct normals on the conic (1,t,t²), so any three form a Vandermonde basis and distinct parameters agree on at most two reads. For p=3, five probes could work only if no projective line in the normal plane contains three of them, counting repeats. Repeats cannot occur, since their point and any other lie on a line. A five-point set with no three collinear would use the four lines through each of its points to meet exactly one other point, so there are no tangent lines. Through a point outside the set, every line would then meet it in zero or two points; their sum cannot be five. Six probes do work: take e₁,e₂,e₃,e₁+e₂,e₁+e₃,e₂+e₃. A nonzero difference of support one generates three nonzero outputs, of support two at least four, and of support three at least three. Thus their distance is at least three, as needed.

The noisy result is for **fixed** probes and adversarial scalar errors. It does not assert the optimum for adaptive errors or for noisy flags. More generally, for fixed probes and t scalar errors, the exact budget is 2t+3 whenever 2t+3≤p+1: puncture 2t coords, use that many conic normals (include (0,0,1) as the point at infinity if needed).
