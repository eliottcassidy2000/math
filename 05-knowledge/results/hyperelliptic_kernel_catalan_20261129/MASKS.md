# The 32 square-sum masks as traces of 1,024 distinct elliptic sections

**PROVED.** The genus-five knot's binary intersection form occurs as half an **integer Mordell–Weil height** on the elliptic surface \(Y^2+Y=X^3+t^{11}\). Of the 32 masks first realized by individual square-sum circuits at order 29, just one has all 32 of its oriented lifts at the *same exact height*. The unique spanning necklace at 32 lies at the opposite extreme and has six different lift heights.

Use the sections \(P_j=P(\zeta^jt)\) in [the rank and height theorem](SECTIONS.md), for \(1\le j\le10\) and \(\zeta\) a primitive eleventh root over \(\mathbf F_2\). Consider the actual 1,024 distinct sections
\[
 S_B=\sum_{j\in B}P_j,\qquad B\subseteq\{1,\ldots,10\}.
\]
Their independence over the integers makes these distinct. If \(k=|B|\), the Gram matrix \(11I-J\) gives \(h(S_B)=k(11-k)\). Here \(h\) is the Shioda self-pairing, normalized by \(h(P_j)=10\).

Map the coefficient mask modulo two to \(\beta=\sum_{j\in B}\zeta^j\in\mathbf F_{1024}\). Those ten powers are a binary basis by irreducibility of \(\Phi_{11}\). The index computation in SECTIONS.md ensures they even span an embedded ten-dimensional subspace of the **full** section lattice modulo two. The conjugation \(j\mapsto-j\) is \(\beta\mapsto\bar\beta=\beta^{32}\). Under the square-sum marking, the projected mask is
\[
 x=\beta+\bar\beta=\sum_{d=1}^5 c_d(\zeta^d+\zeta^{-d}),\qquad
 c_d=\mathbf1_{d\in B}+\mathbf1_{11-d\in B}\pmod2.
\]
At order 29, \(c_d\) is the parity of the circuit's number of edges whose square-sum root is \(d+1\); the seventh-root bit is determined by the odd-root cut. Frobenius orders the inverse pairs by distances \(1,2,4,3,5\). Each projected mask has 32 signed lifts. This is the field trace of coefficient vectors modulo two. Taking the trace of *integral sections* before reducing instead gives pair multiplicities zero, one or two. [Circuit convention and sharp thresholds](../quintic_pollock_29_20261129/REROUTES.md)

If \(w\) of the five bits are 1, choose one sign on those \(w\) pairs and choose both or neither on the other \(5-w\) pairs. The entire multiset of integral heights above this particular mask is
\[
 \left\{\ (w+2r)(11-w-2r)
 \text{ with multiplicity }2^w\binom{5-w}{r}:\quad 0\le r\le5-w\ \right\}.
\]
These are \(6-w\) distinct heights: two distinct integers of the same parity cannot sum to 11. Therefore the full mask is the unique one with a single lift height, **30**, repeated 32 times. The zero mask of the unique size-32 necklace has heights **0, 18, 28, 30, 24, 10**, with multiplicities **1,5,10,10,5,1**. These two masks gave the same six-site path count 15 in the [regular-pentagon readout](../quintic_pollock_29_20261129/FIELD.md). The height distribution recovers the missing weight. The all-ones mask cannot be the projected signature of a single six-edge square-sum circuit of *any* order, by the [global hexagon classification](../quintic_pollock_29_20261129/CIRCUITS.md).

## Recovering the quadratic form from heights

On the ten-dimensional subspace above,
\[
 \frac{h(S_B)}2\pmod2
 =\operatorname{Tr}_{\mathbf F_{32}/\mathbf F_2}(\beta^{33}).
\]
Both sides are quadratic functions of the binary coefficients. On \(P_j\) the left value is five modulo two and the right is the trace of one. The mixed polar coefficient for \(i\ne j\) is \(-1\bmod2\) on the left and the trace of the nontrivial period \(\zeta^{i-j}+\zeta^{j-i}\) on the right, again one. This proves equality. Adding twice another section preserves the left residue because the height lattice is integral and even.

In the even-subset presentation of the knot homology, add the index 0 to \(B\) precisely when \(k\) is odd. The resulting set \(B'\) is even, and \(|B'|/2\equiv k(11-k)/2\bmod2\). The corresponding vector in the knot convention is \(\beta+\mathbf1_{k\text{ odd}}\). Adding 1 does not affect the field quadratic value in this case: if \(k\) is odd then \(\operatorname{Tr}_{1024/2}(\beta)=1\), so the change is \(1+1=0\). Equivalently the linear identification that sends the class of a subset of the eleven indices modulo the all-ones relation to its *even* representative uses the complement for odd \(k\), which leaves \(\beta\) unchanged. Its weight is then \(11-k\), and \((11-k)/2\equiv k(11-k)/2\bmod2\) for odd \(k\). This latter identification is also equivariant for branch rotation. Either convention preserves the intersection pairing and the quadratic refinement on this subspace. [Knot model and its trace fibers](KNOTS.md)

## Simultaneous unit gains on a single arc and a single section generator

Attach a sixth vertex to the regular five-tournament using the mask \(c\), in the Frobenius order specified above. Adding one previously unused \(P_j\) to \(S_B\) changes just one contact bit and hence reverses **one physical tournament arc**. Its signed change of section height is \(10-2k\). On this same step the ordinary Hamiltonian path count can go up by two.

For an explicit case label the positive-side pairs in Frobenius order by \(d_0,\ldots,d_4=(1,2,4,3,5)\). Take \(B=\{1,2,4,-1\}\bmod11\), and append index \(5\). The contact support changes from \(\{1,2\}\) to \(\{1,2,4\}\) in **zero-based positions** on the pentagon. At first the selected pair is adjacent, then the omitted pair is nonadjacent. The [six-vertex formula](../quintic_pollock_29_20261129/FIELD.md) gives **41 to 43 paths**. The elliptic height simultaneously changes from **28 to 30**. Over the whole ten-bit inclusion cube there are 80 additions giving both of these increases; they start at weight four. This programs a physical gain of two at one midpoint. The exact inverse at the exponent-61 perfect midpoint remains open. [Exhaustive joint readout](section_masks.py)
