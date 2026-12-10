# Rank-two Hopf filter: mixed dyadic layers and the exact three-line divisor triangle

2026-12-10 · Lagrange. **PROVED lattice criteria.** Inherit the [finite-isotropy filter](https://github.com/eliottcassidy2000/math/commit/4cb6601639c660ac0edfc8ceef71b9b1e93b7a5c): for rank-two torus weights in a character lattice \(\Lambda\), a pair \(a,b\) passes if the only weight lines present in \(\mathbb Za+\mathbb Zb\) are its two lines. Via the fixed component of the annihilator of this pair and [Nienhaus–Wulle, Theorem E](https://arxiv.org/html/2610.22173v1#S1.ThmtheoremE), passing gives positive Euler characteristic for the original full-torus fixed component in the setting of that reduction. This is not the full rank-two Hopf conjecture.

## 1. Apply parity on just the highest dyadic layer

The [odd-content parity criterion](https://github.com/eliottcassidy2000/math/commit/cc120f023dd93ab56719e8155dc7c25f7550a3df) handles all-odd banks. For a mixed bank, run it on a selected sublattice and keep the even survivors explicit.

Let \(L\subseteq\Lambda\) be a full-rank sublattice. Fix a nonzero class \(c\in L/2L\) which contains weights on at least two distinct rational lines. Choose \(a,b\) from that class to maximize \(|\det(a,b)|\) among its weight pairs. The only surviving weight lines other than those of \(a,b\) must come from weights in \(2L\).

Indeed if \(w=ia+jb\) is a surviving third-line weight outside \(2L\), then \(i,j\) are nonzero integers and \(w\bmod 2L=(i+j)c=c\). Comparing the determinants \(|\det(w,b)|\) and \(|\det(a,w)|\) with the maximum within the same class gives \(|i|,|j|\le1\). But their sum is even, a contradiction. The use of a *class-wise* maximum is essential: the surviving third-line weight, if odd, is in the same measured class, and there is no need to compare it with other colors.

There are three nonzero classes in \(L/2L\). Consequently:
* Even with arbitrary even-content weights, let \(h=\max_w\max\{j:w\in2^j\Lambda\}\). If the weights attaining \(h\) occupy at least four distinct lines (or two distinct lines with the same class after division by \(2^h\)), take \(L=2^h\Lambda\). There are no weights in \(2L\), so the pair passes.
* With even weights present at a chosen scale, the proof still isolates the odd directions. It reduces the remaining test to the even weights in the generated sublattice, not to every even weight anywhere.

The parity test is not permission to discard even weights from a pair's lattice. For instance \((1,1),(1,-1)\) have the same parity and their span contains \((2,0)\) on a third line if this even weight is present.

## 2. Exact failure classification on three lines with arbitrary multiples

For exactly three distinct lines, let \(a_*,b_*,c_*\) be their longest occurring weights, with signs adjustable. The finite-isotropy test fails **if and only if**:
1. the longest weights form an additive triangle (up to signs and ordering, \(c_*=a_*+b_*\)); and
2. on each line every occurring weight is an integral divisor of that line's longest weight (up to sign).

To prove necessity, maximize the determinant over all pairs; the chosen pair \(a,b\) consists of longest weights on its two lines. Since it fails, there is a third-line weight \(w=ia+jb\). Both determinants against \(w\) are at most the maximum, so \(|i|=|j|=1\). After signs \(w=a+b\); it is longest on the third line as any longer one would exceed the determinant maximum. Now choose an arbitrary smaller positive weight \(a'=ta\) on the first line (\(0<t\le1\)) and pair it with \(b\). A third-line witness is \(w'=s(a+b)\) for \(0<s\le1\), signed positive. Its coefficient on \(b\) in the \((a',b)\) basis is \(s\), which must be an integer. Thus \(s=1\) and its coefficient \(1/t\) on \(a'\) is integral. For the second line interchange \(a,b\); for the third line use the same argument with the relation \(b=w-a\). This proves divisibility on all three axes. Conversely a pair of weights on different lines spans both of the corresponding longest weights by the divisibility condition, and therefore contains the third longest weight by the additive relation.

For primitive weights and an effective action, the longest weights are the three primitive generators and together generate \(\Lambda\), by faithfulness of the isotropy representation at a fixed point. The additive triangle then means the first pair is an integral basis. This recovers the three-line part of the [primitive classification](https://github.com/eliottcassidy2000/math/commit/872a4adddbbece698267540fd6c49fe91a0f24ce). Without primitivity, the longest triangle in the failure certificate need not be unimodular even for an effective representation: take \((1,0),(0,1),(1,1)\) and three times each of them. The six weights still span the full lattice; every pair across lines keeps the remaining longest direction. This example certifies failure of this method, not negative Euler characteristic.

The shared mechanism with [clipping the Pollock gap matrix](pollock_cross_gap_margin_reconstruction_20261210.md) is to strip out a finer divisibility layer before applying a maximality argument. The rest of the weight space is not determined by parity. In particular no conclusion here is asserted for arbitrary configurations of four or more lines when their even-content survivors defeat the test.
