# Fourth-power labels still miss the hidden elliptic 16-torsion

The [same-prime isogeny ladder](https://github.com/eliottcassidy2000/math/commit/a369c02b5990a24ba5bc4871efc07f333d5da5cf) makes ordinary Paley K4 cards whose deeper rational torsion differs at identical trace. It survives a stronger test: **every one of the six branch differences can be a fourth power**, for every rung with full rational 8-torsion. Thus recoloring every arc by its entire quartic character does not cure the loss.

More precisely, fix K>=4 and a prime \(p>7000\) with \(p\equiv1+2^{2K}\pmod{2^{2K+1}}\). In Hadamard's trace-2 ladder retain the rungs \(j=3,\ldots,K\). They each admit a physical quartic card with all six nonzero differences fourth powers (either sign). The consecutive isogeny and all Frobenius traces are preserved by finding those presentations. Consecutive rungs with \(j\ge4\) agree on rational torsion through level \(2^{j-1}\) and differ at \(2^j\), even with the six extra quartic labels retained.

## Where full rational 8-torsion enters

Over any odd finite field with \(q\equiv1\pmod8\), write a curve with full rational 8-torsion as a monic cubic with distinct rational roots \(e_1,e_2,e_3\). Every root difference is already a square by the [Bekker–Zarhin halving criterion](https://arxiv.org/abs/1702.02255). Fix i and write \(r_j^2=e_i-e_j,\ r_k^2=e_i-e_k\) for the other two roots. One half of the root point i has \(x=e_i+r_j r_k\), by the root-point halving formula (the sign can be chosen freely). Since this point also has a rational half, both
\[
x-e_j=r_j(r_j+r_k),\qquad x-e_k=r_k(r_j+r_k)
\]
are squares. Their nonzero ratio makes \(r_j/r_k\) a square. Thus the square-root characters of the two differences at each vertex agree. A square root of -1 is itself a square when \(q\equiv1\pmod8\), so reversing a difference does not change that square-root character. It follows that all three differences have the same quartic character. They can all be made fourth powers by scaling x by a square of the suitable quartic class, with the corresponding rational y rescaling preserving the curve.

## Turn the cubic into an all-fourth-power quartet

Choose a pole h with all three \(h-e_i\) nonzero fourth powers. Such a pole exists uniformly for \(q>7000\): expand their three indicators in the four powers of an order-four character. On the \(q-3\) allowed poles the constant term is \(q-3\); by the [Weil character sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), a nontrivial term supported at k roots contributes at most \((k-1)\sqrt q+(3-k)\) in absolute value. There are \(9,27,27\) terms with \(k=1,2,3\) respectively, so the pole count is at least \((q-48-81\sqrt q)/64>0\). This uses the distinct-root version of the bound; every listed nontrivial term has a root exponent 1, 2 or 3 and is not a fourth power.

Invert about h. The quartet is \(0,(e_i-h)^{-1}\) and its differences are products and quotients of fourth powers, because \(-1\) is a fourth power here. The transformation of the cubic to the monic quartic can only twist by the product of the three pole values; it is a square, so the curve is unchanged over the field.

## A smaller literal collision

Over \(\mathbb F_{241}\) the cards
\[
\{0,15,16,40\},\qquad \{0,24,107,201\}
\]
give groups \(C_8\times C_{32}\) and \(C_{16}\times C_{16}\), respectively. Their monic cubic presentations are \(x(x-1)(x-10)\) with pole 16 and \(x(x-1)(x-16)\) with pole 10. In both cases all six differences are fourth powers, and each curve has 256 points (trace -14). Successive rational doubling-kernel sizes through exponent five are \(4,16,64,128,256\) and \(4,16,64,256,256\). Thus even the quartic-colored relation and complete Frobenius polynomial, together, miss rational 16-torsion. This is a finite-field limitation on that dictionary, not an arithmetic height statement.
