# Three extra edge units make the tetrahedral optimum cyclic

The [four-label tetrahedral bound](https://github.com/eliottcassidy2000/math/blob/3a61b82f51ebd8392ea85afdb41d824e59adc56e/research/hadamard-gilbreath-four-label-shore-tetrahedral-torsion.md) also holds sharply for **cyclic** torsion. In its planar construction, keep the same endpoint labels and give the dual path 1–2–3–4 weight h+1 on each of its three edges; all other dual edges retain weight h. All primal route lengths are still even, so the three pair projections remain injective. With 12h+8 total colors, the reduced Laplacian after grounding face 4 is
```
[ 3h+1   −h−1    −h   ]
[ −h−1   3h+2    −h−1 ]
[ −h     −h−1    3h+2 ]
```
Its determinant is 16h³+24h²+10h+1=(2h+1)(8h²+8h+1). The Smith quotient is cyclic: setting s=h+1, two of its two-by-two minors equal (2s−1)² and 8s²−9s+2. Any prime dividing the first minor is odd and has 2s=1 mod p; then the second minor is −1/2 mod p. So the gcd of the two-by-two minors is one. Padding by unused colors gives the sharp leading coefficient 1/108 at every large size, even under cyclicity.

For instance h=2 gives 32 colors and one cyclic factor of order 245. Equal weights at the tetrahedron leave three Smith layers; a *named path* of extra route length removes the two small layers without sacrificing the leading cubic scale. This is the finite mask model, not prime realization.
