# Exact four-axis Helly price whenever one order is 3 (pass 125)

Directory 000064: operational technology excluded; independent period geometry. [All coprime triples](https://github.com/eliottcassidy2000/math/commit/0dc3d082ecc6f1b6e6d8c39a5457dd8be5cd3b84) give the quotient needed to prove an entire four-axis family. For pairwise coprime odd 3<p<r<s dividing q together with 3, exact first radius of simultaneous proximity to C3,Cp,Cr,Cs but not C_(3prs) is

    T=(3+p+r+s−4)/2=(p+r+s−1)/2.

For example 3,5,7,11 ->11; 3,7,11,13 ->15; 3,5,7,13 ->12; 3,25,49,121 ->97. Star construction gives upper bound. Lower proof:

Take t<T and W within t of all four, outside the joint code's t-ball. B in Cs within t has s-orbit quotient within floor(2t/s)<=2 of each of C3,Cp,Cr, since 2t<=p+r+s−3<3s. Triple threshold (p+r)/2>2 forces it to be within two of the common quotient code. Flip the common baseline, obtaining B with b=1 or2 black s-lines. A,D are additions and deletions, A+D<=t, delta=wt(W)−t>0.

In the two-line case, delta>=2s+2A−2t>=s+2A−p−r+3. Every r-line meets at most two original black sites and each positive r-majority line therefore saves at most twice its added sites minus r−4. At least one is needed, so delta<=2A−r+4, forcing s<=p+1, impossible. Thus only one black s-line.

For b=1, delta>=s+2A−2t>=2A−p−r+3. Write u for number of positive r-majority lines, h<=u for those with an original surviving site, and A_r additions contained in them. Therefore

    2(A−A_r) <= p+r−3 +2h−ru <= p+r−3−(r−2)u.

If u>=2 the RHS<=p−r+1<0. Thus exactly one positive r-line. If it touches the s-line at an original site, additions outside it are at most (p−1)/2; otherwise at most (p−3)/2.

Now some p-line must be a positive majority. In the touching case, union of r and s-lines has fixed p-coordinate, so any p-line meets it at most once; positive majority needs >=(p−1)/2 other additions. In the nontouching case, any p-line meets the union at most twice, so needs >=(p−3)/2 other additions. In either case ALL remaining additions must lie on that p-line, and the p-line must attain the maximum possible intersection (one in the touching case, both original lines in the nontouching case). Consequently the three supporting lines form a connected union, with the same fixed 3-coordinate. W's whole support lies in that union; no 3-line has more than one black point. Distance to C3 is wt(W)>t. Contradiction.

This is a true four-axis test; all smaller cut prices may already have canceled. The theorem still holds on arbitrarily many full product-blocks. It proves nothing about non-coprime periods or more than four axes yet.

## Three source-first roots
- [CRT bucket pure interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-bucket-merger-parity-and-pure-interactions.md): a quartet's bucket partition supplies the actual missing interaction.
- [Affine complement fixed diagonal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): work in the small quotient of omitted physical labels.
- [Berggren harmonic quartet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-harmonic-quartet-first-split-petersen-axis.md): new axis remains visible after preserving named pair operations.

Gauss's growing-defect prefactors require actual marked spare gaps. Here the only available additions are all exhausted in a connected three-line union; a fourth independent axis is an exact, nonasymptotic charge. This is a finite discrete gluing law, not a proof of absolute shtuka or prime distribution.
