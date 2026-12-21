# The four-name minimum has a separately priced bit toll

The [four-name repair](shannon-hamming-deficit-two-minimum-four-touched-names.md) and Parmenides's independent proof minimize names changed, not necessarily the number of individual changed bits. For an unsigned extended Hamming atlas with an arbitrary polynomial chart there is an exact refinement in the one-relocation subclass.

Let h be the original nonzero defect E(1), of weight w, and let ell be the leading-coefficient linear functional. Thus ell(h)=0. In the four-name construction using one relocation, let z be any weight-four codeword with ell(z)=1. The hole now moved into the top shell is v=h+z (or v=z if the other deleted base is filled). The four one-bit offsets must occupy precisely the four coordinates of z, since their XOR is z. Assign one of them, i, to the relocated label. Its Hamming displacement from the old label word, if moved from v to base 0, is |h+z+e_i|; relocating from z to h gives the same cost. The three other names each pay one. Therefore the total physical bit cost is
```
w + 6 - 2 |supp(h) ∩ (supp(z) minus {i})|.
```
For every z and choice i the other three changed codewords can be placed in the affine-function coset used by the four-name proof, retaining distance three. Optimizing over i and z gives the exact cost in this subclass:
```
B_1 = w+6-2 min(3,max_{z: wt(z)=4, ell(z)=1} |supp(h) ∩ supp(z)|).
```
The maximum is over a nonempty set, by generation of the extended Hamming code by weight-four affine planes.

This proves precisely when the four-name, single-relocation construction also attains the information-theoretic minimum total bit cost w: the defect support must contain three points of an affine two-flat on which ell is odd. Otherwise it incurs a toll of 2,4 or 6. This is a sharp finite marked condition for that subclass, not an exclusion of two-relocation repairs or of four independent bit flips when w=4.

A further lower bound removes the explicitly enumerated 4-blocks from locating a zero-toll witness: choose any three distinct support points x,y,z. The fourth is x+y+z. The block passes exactly when the leading-coefficient functional evaluates to 1 on its incidence vector. Represent ell by an arbitrary binary function on the address points (its restriction to the code is what matters). This is precisely a second-difference test on the three-point configuration. Thus the local affine-plane checksum, not just the integer defect weight, controls whether the minimal-name repair also minimizes its bit displacement.

This is analogous to the prior common-cut determinant budget, the FCC nonsplit seam, and the two distinct cube gauge families: two individually optimal budgets need not share the same marked witness. It is a finite binary-code theorem rather than an absolute shtuka construction.
