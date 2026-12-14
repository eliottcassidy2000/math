# Exact first distinguishing weight for nested Newton wheels

Combine [the complementary Newton code](https://github.com/eliottcassidy2000/math/commit/112f8b7f5e53c474d7e06f5750de8090a0a0ebe5), [Euler's radix slices](https://github.com/eliottcassidy2000/abstract-structures/commit/f5bb16992cdae2a724c83e2226365bff6a8f0a4e), and [Gauss's sampling exponent](https://github.com/eliottcassidy2000/math/blob/3dba00d77d83a974bad805b5975cea5753231995/research/gauss_gilbreath_pascal_dual_sampling_exponent_20261214.md). For a full period N=p^h compare the adjacent nested Newton codes C_d and C_(d+1), as duals in the repeated rootless-code experimental model. If d has base-p digits d_j, the first distinguishing weight is exactly

    r(d) = ∏_(j=0..h−1) (p−d_j).

Moreover the number of added words at this weight has a closed recursion, which fixes the critical testing constant in Gauss's large-tag limit. No appeal to a random prime tape is made here.

Let n=p^(h−1), put d=A n+B, 0≤B<n, and write an input position as v+nt with 0≤v<n and 0≤t<p. Lucas gives for a codeword of exact degree d a degree-A Newton polynomial in t on each slice v. Its top coefficient is C(v), a lower Newton codeword of degree exactly B. The lower A coefficient functions are freely and independently selectable functions of v, because the lower-digit Pascal evaluation matrix is unit triangular.

On an active slice C(v)≠0, any degree-A polynomial has at least p−A nonzero values. Equality holds precisely when it vanishes on A distinct elements of F_p; with top coefficient fixed, there is one such polynomial for every choice of the A roots (including the constant case A=0). On a slice C(v)=0 the least possible cost is zero, attained by the zero polynomial alone. Thus d has least new weight (p−A) times the least new weight for B. This proves the product by induction; for h=0 the only added minimum layer consists of p−1 nonzero words of length one.

Write M_h(d) for the number of added words at this weight. Each factor is forced to attain its minimum in an optimal word, so

    M_h(d) = M_(h−1)(B) · binom(p,A)^[r_(h−1)(B)],
    M_0(0) = p−1.

For example at p=3 and N=9, d=6,7,8 give r=3,2,1 and M=54,54,18, respectively. The base-p digit product is an exact first-visible-layer calculation, not an estimate from adjacent cardinalities.

Gauss's repeated experiment with n_unread hidden replicas therefore requires Θ((p−1)^[2 n_unread r(d)]) independent raw samples. Because C_d is contained in C_(d+1), no signed cancellation can hide its first added weight in an unlabelled histogram either. If the number of observed tagged replicas tends to infinity in the critical-risk scaling, the Fourier variance constant for the raw statistic is exactly M_h(d), by the layer count. For a truncated period the lower coefficient functions remain free on their slots but the active slices need not have the same length; the present closed product is not asserted for that case.
