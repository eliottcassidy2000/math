# What local product tests retain in cubic 3-torsion averages

The seminar attachment matches [Bhargava's Hexagon preprint](https://hexagonmath.org/pdf/2612.03646v1), rather than the unrelated arXiv paper with the same number. Its Theorem 6 counts classes satisfying products of local subgroup conditions; each local quadratic-algebra identification is only defined up to inversion, which preserves those tests. The marked lattice in §3 compensates for conductor and local-mark volume before taking its product integral. This note gives an exact observation theorem for the localization register. It does not assert new arithmetic equidistribution.

Fix a positive-density family as in Theorem 6, with local groups held fixed, and choose a marked identification on each local elementary 3-group. One can also work on fixed linear quotients of those groups. Let V_i=F_3^(d_i) and V=⊕V_i, D=sum d_i. The averaged measure of the localized **nonidentity global classes** is invariant under simultaneous inversion x→−x. Such a measure may have an atom at the zero address (a globally nonidentity class can be locally zero). Keep that atom.

**The exact number of additional real linear reads needed to recover the marked joint first moment is**
```
(3^D+1)/2 − product_i (3^(d_i)+1)/2.
```
One can take diagonal hyperplane counts, omitting one projective functional in each orbit under independent block sign changes. In k one-dimensional blocks the number is (3^k+1)/2−2^k. These are linear observations of first moments, not a count of physical local primes or a theorem about second moments.

## What the product counts see

Let G act by independent signs on the blocks. Every product of subspace indicators is G-invariant. Conversely each block orbit is either {0} or {v,−v}; the latter indicator is 1_{span(v)}−1_{0}. Tensoring gives every G-orbit indicator. Thus the entire observable is exactly the block-sign symmetrization of the joint measure, of dimension product_i (3^(d_i)+1)/2. The space of all simultaneous-inversion-even measures has dimension (3^D+1)/2.

A smallest ambiguity has two one-dimensional blocks. The two mass pairs at ±(1,1) and ±(1,−1) have precisely the same product reports. They can even occur as localization measures of abstract one-dimensional source groups, taking their two nonidentity elements. The diagonal condition x_1=x_2 separates them. This example makes no claim about realizing both by actual cubic fields with prescribed local data.

## Minimal diagonal completion

For a linear functional l on V take the Fourier coefficient with a primitive complex cube root of unity. Inversion invariance makes it real and gives
```
Fourier_mu(l) = (3 mu(ker l) - mu(V))/2.
```
The product data determine Fourier coefficients of the G-symmetrized measure, hence the sum of the original coefficients over each dual orbit under G. Identify l and −l; the zero coefficient is the known total. Read one kernel for every remaining projective nonzero functional **except one in each dual G-orbit**. Recover the omitted coefficient by subtraction from the known orbit sum. Fourier inversion gives the whole marked measure. The number of new reads is the difference of dimensions above. It is minimal even on nonnegative measures: perturb a strictly positive simultaneous-inversion-even measure by a small vector in the kernel of any smaller combined linear bank, so positivity cannot remove the ambiguity. If desired, all such nonnegative even measures up to scaling are mixtures of localized nonidentity points of rank-one abstract groups: use each line to give its two opposite marks, allowing the zero map for the zero address.

## Arithmetic handoff

Theorem 6 predicts the individual factor masses by local orders and supports a uniform predicted measure on the product, but its product reports alone cannot verify the diagonal kernel counts of that prediction. To do so, first retain the local identifications in a common marked convention (global reversal still preserves each kernel). Then extend the counting argument to the finitely many selected non-product tests, or equivalently its finite Fourier contrasts. The §4 integral and orbit count may offer a route because any function on the finite marked product expands in product functions. The input not furnished just by Theorem 6 is the count with **oriented** local cylinder functions, which are not independent-inversion invariant. Do not replace that input by unmarked subgroup counts.
