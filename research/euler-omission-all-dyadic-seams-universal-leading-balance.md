# The leading zoom profiles balance at every interior dyadic seam

The [two-profile theorem](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md) shows exact leading balance at 1/2. In fact the leading (3/4)-profile always cancels between the two sides of **every interior dyadic seam** of the marked four-label law. The entire signed imbalance, at every sufficiently fine dyadic resolution and for every reflected distance test, is a multiple of the origin law G. The corresponding (1/2)-profile need not cancel.

Let z be a noninteger dyadic point in (0,2), with minimal fractional depth m. Its adjacent cells at depth m share a prefix of length m−1 and differ in the final bit. Let x be the nonnegative row of that common prefix, with its actual initial integer mark. Form the two oriented rows x M_0 J and x M_1, using the bit matrices and reversal of the two-profile theorem. Write a=(4,0,1,0,0,0)^T for the origin coefficient and b=(0,4,0,6,0,4)^T for the seam coefficient. The matrix identities are
```
 M_1 b = M_0 J b = (16,0,4,4,0,16)^T,
 (M_1−M_0 J) a = (4,−4,6,−6,4,−4)^T = D.
```
These are direct products of the displayed six-state carry matrices. Denote by μ_R and μ_L the finite measures obtained by reflecting each side to unit distance at resolution 2^(-m-k). Then for k≥2 the exact signed measure is
```
μ_R−μ_L = [3·4^(k−1) xD / (4·8^(m+k))] G
        = [3 xD·2^(−k)/(16·8^m)] G.
```
At the integer seam z=1, the identical reflected laws are already proved [here](https://github.com/eliottcassidy2000/math/blob/577920b0e1fb02c46fbd60e8cfbd3bd4e39e88c0/research/euler-omission-four-label-exact-seam-zoom.md).

In particular there can be no dyadic seam with a nonzero signed leading term of exponent log_2(4/3). The two-sided mass exponent can still equal that value whenever the common inward coefficient x M_1 b is positive. If that coefficient vanishes, both sides have only the origin law at fine scales (or are empty); the same signed formula applies. Complete balance is now exactly the single named linear test xD=0. At 1/2 use x=e_0 and m=1, recovering the known right excess (3/16)2^(−(m+k)). This is a structural identity of the reference digit model, not a theorem for the unrestricted Erdős problems.
