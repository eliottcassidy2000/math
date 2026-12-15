# Rule 90 boundary: the marked phase depths are exactly the powers of two

This is the linear control for the [Rule 30 boundary Pascal transfer](https://github.com/eliottcassidy2000/math/blob/bd562cddd6af05ba2e38f2c9fa3433616714bc19/research/rule30_phase_mark_density_half_pascal_transfer_20261215.md). For any finite nonempty Rule 90 seed aligned at its rightmost live cell, the exact moving-right-boundary period through depth K is
```
P(K)=2^(1+floor(log2(floor(K/2)))) if K≥2, and P(K)=1 for K<2.
```
Thus the doubling marks are at depths 2,4,8,… for every seed. At the mark of depth 2^(j+1), the observed bit is the j-th bit of time, numbered from zero, XOR a function of lower time bits and the fixed seed. For a single live seed that correction vanishes.

To prove it, work in F₂[[z]]. With A(z) the right-edge seed series (A(0)=1), the move becomes
```
U_t(z)=A(z)(1+z²)^t.
```
This follows from the ordinary XOR of the two neighbors: in the moving coordinate they land at depths k and k−2. Multiplication by a unit A cannot alter the first changed depth. For n>0 write n=2^v m with m odd. In characteristic two, (1+z²)^n−1 has first degree 2^(v+1), with coefficient one. Thus U_(t+n) and U_t first differ at depth 2^(v+1) for *every* t: the marked bit does not depend on where in the orbit the comparison starts. This gives the period formula. At depth 2^(j+1) every other term in the coefficient convolution has binomial index below 2^j, so in general an arbitrary seed contributes lower-bit corrections there. However the exact comparison between times differing in bit j while sharing lower bits is still a fixed toggle. More precisely u_t(2^(j+1)) = time_bit_j XOR a named function of earlier bits, and that function is zero apart from the initial bit for the single live seed. This marks the same lower-bit corrective structure as the nonlinear boundary, but at universal geometric depths.

For the one-sided binary Pascal difference rule used as the parity layer of Gilbreath, the geometric rescaling removes the factor two: use (1+z)^t and a one-sided tape with a marked first nonzero coefficient. The first changed offset under a time step n is 2^v. This is an exact result for that binary rule, not for orange heights or a comparison of consecutive primes across two chambers. The corresponding tournament mnemonic is the four-vertex XOR chart: parity reads the toggle, while the two named responses still matter over the integers.
