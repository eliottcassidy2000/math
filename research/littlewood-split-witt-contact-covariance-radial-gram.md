# Contact covariance is a radial Gram kernel

The [nine-cube census](https://github.com/eliottcassidy2000/math/blob/08a8193fb90a166344b305212ec5157eea253ade/research/split-witt-nine-cube-saturated-contact-spectrum.md) computes the conditional contact histograms for the two size-20 shore types A and B. Their common first moment hides which pair of types was used. The second moments satisfy an exact inequality in *every* cube dimension, and at fixed shore size equality has a complete characterization.

## The kernel

Write E for the even-weight subgroup of F_2^n, with M=2^(n−1), n≥1. For any shore S in E put F_S(v)=sum_x 1_S(x)1_S(x+v) and let R_S be its average under coordinate permutations. Thus R_S(v)=D_S(|v|)/binomial(n,|v|), where D counts ordered pairs **including** the diagonal. Extend by zero off E. Write A for cube adjacency, (Af)(x)=sum_i f(x+e_i), and use the unnormalized counting inner product. Let C(S,T) be the number of contacts with a uniform coordinate permutation and uniform odd translation applied to T. If both shores have minimum distance at least four, these contacts form a matching; the moment identity itself requires no distance hypothesis.

Conditional on a permutation, summing C² over odd translations gives M^(-1) times the pairing of the autocorrelation of A1_S with the permuted F_T. Autocorrelation commutes with this convolution in the form F_(Af)=A²F_f, as seen by expanding the two neighbor choices. Averaging the permutation then gives

    E C(S,T)² = M^(-1) <A R_S, A R_T>.
    E C(S,T)   = n |S| |T| / M.

In particular, subtracting n |S|² / M from each odd coordinate of A R_S gives a feature map whose Gram matrix, divided by M, is the **variance of cross contacts**. The analogous uncentered identity for distance-one walk counts needs no code classification.

## Strict equal-size criterion, including even dimensions

Suppose |S|=|T|. Centered or uncentered, the diagonal-minus-mixed difference is exactly

    E C(S,S)² + E C(T,T)² − 2 E C(S,T)²
       = ||A(R_S−R_T)||² / M.

The same identity holds for factorial second moments since the means cancel. It is nonnegative. It vanishes **exactly when the ordinary distance distributions agree**.

Indeed, on full cube characters of weight j, adjacency acts by n−2j. The radial space has one dimension per weight, spanned at weight j by the sum of all those characters. In odd dimension A has no kernel. In even dimension the only radial null direction is the weight-n/2 character sum. Its value at v=0 is binomial(n,n/2), not zero. But the difference of the two radial profiles at 0 is |S|−|T|=0. Thus this null direction cannot give an exception. The same argument shows why one must retain the diagonal when using this kernel for arbitrary sizes.

For the nine-cube A/B classification the exact gap is (188137+188118−2·188071)/1008 = **113/1008**. The same radial test cannot distinguish shorings whose pair-distance distributions coincide. Named reports or higher correlations are then genuinely different information.

## Walk probes give a full frequency separation

Replace adjacency in the contact read by an odd-length walk count A^ell, keeping multiplicity and the same random alignment. The diagonal-minus-mixed difference becomes M^(-1)||A^ell(R_S−R_T)||². Let P_j denote orthogonal projection to Fourier weight j; fold j and n−j and denote the sum of their squared norms by B_j. At ell=2s+1 the observations are

    (1/M) sum_{0 <= j < n/2} (n−2j)^2 B_j ((n−2j)^4)^s.

The nodes (n−2j)^4 are distinct. Hence the first ceil(n/2) odd walk lengths determine every noncentral folded energy by a Vandermonde inverse; at equal size j=0 is identically zero, so one fewer read suffices. The central character, if present, is invisible to odd walks; the equal-size diagonal constraint nonetheless ensures that no nonzero radial discrepancy is invisible to all probes. This is a cube version of the archival [radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): a finite list of return lengths separates energies, not named phases or arithmetic gluing.
