# Sharp robust address thresholds for the two-bit XOR chart

In [Euler's two-threshold test](https://github.com/eliottcassidy2000/math/blob/db5ce14bb629a580fe8f698d05b095d74b2b5d1c/research/absolute-shtuka-two-bit-xor-sharp-two-address-thresholds.md), U is uniform on [0,1] and the three nominal conditional sign means are f(u)=2u−1. The prescribed unconditional sign pair correlations are zero. Keep the signs individually fair. Let eta be the permitted error in each conditional sign mean (either pointwise almost everywhere or binned against the average of f within the indicated bin), and delta the permitted absolute error in each unconditional pair correlation. The exact full-resolution frontier is

    delta_min(eta)=max(0, ((max(2−3eta,0))²−3)/9),     eta≥0.

For every eta for which the frontier is positive, just two thresholds already force the same frontier at that eta. They are at 1/3−eta/2 and 2/3+eta/2, not the unperturbed thirds. For the symmetric maximum norm eta=delta, the best detectable sharp gap is (7−3√5)/6 ≈0.04863. At unperturbed thirds the symmetric gap is only 1/21.

## Proof

For S the sum of three signs, its four possible values are −3,−1,1,3. The smallest possible second moment at a fixed mean m is g(m)=max(1,4|m|−3). Under uniform conditional tolerance eta, |E[S|U=u]| is at least 3(|f(u)|−eta)_+. Integrating the envelope gives

    E[S²] ≥ 1+(2/3)(2−3eta)_+².

Indeed when eta<2/3 the excess on two ends is a pair of triangles, each with base 1/3−eta/2 and height 8−12eta; when eta≥2/3 it vanishes. Since E[S²] ≤ 3+6delta, this proves the lower bound.

The same excess is obtained by the three bins made by the shifted thresholds, when eta<2/3. In each outer bin f is of one sign and its shrunken mean lies on a single linear piece of g. The middle bin has zero mean by reflection and all shrunken values there lie in the flat part of g. Thus Jensen loses nothing at these thresholds. No other partition certifies a greater bound for a fixed eta, since a full-resolution construction works at the claimed error.

For that construction take m(u)=3 sign(f(u))(|f(u)|−eta)_+, and conditionally mix the adjacent possible S values bracketing m(u). This attains the moment envelope. Given S, choose uniformly among sign triples of that sum. Reflection ensures the three signs individually have zero mean; permutation symmetry makes all three correlations equal. If the bound is positive the construction attains it. If the envelope falls below 3, interpolate, without changing the conditional means, with the mixture on S=±3 (overall second moment 9) until the moment is 3. Then delta=0. At nominal thirds, the needed mean magnitudes on the outside bins are (2−3eta)_+, giving delta_min=max(0,(1−12eta)/9); the same construction applied at bin-level realizes equality (or interpolate). At equal eta and delta this is 1/21. With moving thresholds solve 9delta²−21delta+1=0 for the smaller root.

This describes a classical approximation to finite reports, not an inconsistency in the source axioms or an arithmetic scalar law. It separates the lattice restriction on the sum of median signs, the loss from threshold placement, and the metric on reports (here conditional means and pair correlations, not unnormalized joint masses).
