# A center that survives the quotient: 1, 2, 4, 24, 88 and 288

**Main result.** Deleting the fixed vertex of a reversing involution defines a true map from odd self-converse tournament classes to even self-converse tournament classes. Its fibers are exact orbits of central binary words. At sizes six and seven this gives a single construction involving all six marked numbers: \(24\) is the symmetry group size on a sign sheet, \(288\) is its six-vertex Burnside numerator, and \(88=10\cdot8+2\cdot4\) is the next-order count. The \(1,2,4\) channels are not decimal coincidences: the order-three stabilizer acts on four parity addresses as one fixed plus three cycling, and there are two equally arranged parity sheets.

Past inputs: [the two 88s and the seven-vertex Burnside calculation](../blue_black_euler_means_and_two_88s_20261205/README.md), [even/odd path-center metagraph](../metagraph_even_odd_center_buckets_20261209/README.md), [24/25 order switch and the atom with \(R_2=288\)](../chanpak_return_ring_order_intervals_20261209/README.md), [24-cell lattice count and the mod-24 budget](../pollock_moore_solid_axes_20261209/README.md), [three-bit Ferrers syndrome](../square15_ferrers_singer_syndrome_20261209/README.md), [64-phase aliquot recovery](../aliquot20_phase_tomography_20261209/README.md), and [the decimal theorem in this session](DIGITS.md).

## 1. A canonical quotient map, not the path-center map

A reversing involution \(s\) of a tournament takes each arc to an arc of the converse orientation. It fixes at most one vertex, since the orientation on two fixed vertices could not reverse. Every self-converse tournament admits such an involution: its automorphism group has odd order (an involution would swap endpoints of an arc), and the square of any reversing permutation is an automorphism, so the odd part of its order can be powered away. All reversing involutions are conjugate by actual automorphisms: if \(s,t\) are two, \(a=ts\) is an automorphism of odd order, \(sas=a^{-1}\), and \(a^i s a^{-i}=a^{2i}s=t\) for \(2i\equiv1\bmod |a|\).

It follows that deleting the fixed vertex of a reversing involution at odd order \(2k+1\) gives a well-defined **unmarked** self-converse class at order \(2k\). This is precisely where the recent central-path result needed an extra mark for general tournaments: the involution selects the center here, and selecting a different involution only changes it by relabelling. Write its \(k\) exchanged pairs as \(i^\pm\). The extensions by a fixed central vertex are its \(2^k\) binary contact words (one direction to each pair representative, the other forced). Two extensions over the same parent class coincide exactly under \(G=C_{\mathrm{Aut}(T)}(s)\), which acts by signed coordinate permutations. For necessity an isomorphism of extensions may first be adjusted by an automorphism of its target to carry the named reversing involution to its counterpart, by the conjugacy just proved; it then preserves the fixed vertex. Sufficiency is the literal extension of an element of \(G\).

**The two parity buckets are isomorphic as \(G\)-sets.** Choose any orbit of \(G\) on pair coordinates and toggle all its bits in every word. Its size is odd because \(|G|\) is odd. The toggle commutes with every signed permutation from \(G\) and exchanges the two word parities. Thus even and odd center addresses have the same orbit size distribution, not just the same number of orbits. For \(b\) independent **decorations** by central words (not \(b\) fixed tournament vertices), choose the toggle in each word independently. All \(2^b\) parity buckets are isomorphic.

## 2. All-order counts and one binary digit refinement

Fix a labelled pairing and let \(W_k=C_2^k\rtimes S_k\) be its centralizer acting on self-converse orientations for that reflection. The sign of a relabelling is the parity of the number of internal pair swaps. The physical orientation sign \(\epsilon=\prod_{i<j}(2A_{ij}-1)\) transforms by this sign; consequently all stabilizers lie in \(W_k^+\), the index-two subgroup of even relabellings. Each full orbit meets either orientation-sign sheet in a single \(W_k^+\)-orbit. Even order has \(2^{k^2}\) orientations before halving, one intra-pair bit and two bits per pair of pairs. Adding a central word multiplies by \(2^k\). Every odd-order element fixes equally many orientations on either sign sheet: toggle all intra-pair edges of an orbit of its pair permutation, of odd length.

Let \(\lambda=(\ell_1,\ldots,\ell_c)\) be a partition of \(k\) into odd parts, \(D(\lambda)=\sum_{i<j}\gcd(\ell_i,\ell_j)\), and \(z_\lambda=\prod_\ell \ell^{m_\ell}m_\ell!\). An odd-order signed pair permutation with underlying type \(\lambda\) is conjugate by internal pair flips to the unsigned permutation: each cycle has even total flip. There are \(2^{k-c}\) acceptable sign choices for each permutation of this type. There are \(c\) free intra-pair choices and two free choices per orbit of the unordered pairs of pair labels. A single cycle contributes \((\ell_i-1)/2\) such orbits, two distinct cycles contribute their gcd, and no odd-order monodromy swaps endpoints. Thus on the even board the exponent is \(k+2D\). Each independent central word contributes \(2^c\). Even-order elements fix no tournament, since their power would be a forbidden involution. Burnside gives
\[
 \boxed{F_k(b)=\sum_{\lambda\vdash k\ {\rm odd}}\frac{2^{k+2D(\lambda)+(b-1)c}}{z_\lambda}} .
\]
Here \(E_k=F_k(0)\) and \(O_k=F_k(1)\) count self-converse classes at orders \(2k\) and \(2k+1\), respectively. For \(b>1\) this counts actual decorated even boards, not extra fixed vertices of a tournament.

At \(k=3\), \(W_3^+\) acts faithfully as \(S_4\) on four even center words: its translations are the even bit patterns and coordinate permutations permute their three nonzero patterns. Thus \(|W_3^+|=24\). On one sign sheet the even board has 256 orientations. The only nonidentity elements with fixed points are the eight order-three elements, each fixing four. Hence its Burnside numerator is \(256+8\cdot4=\mathbf{288}\), with \(288/24=12\). Stabilizers have order either 1 or 3; the orbit sizes 24 and 8 and the mass 256 force ten trivial-stabilizer and two order-three-stabilizer classes. In either central word parity a 3-cycle fixes one address and cycles the other three, so two parity sheets give \(2\cdot2=4\) lifts over each exceptional parent, not eight. Thus \(O_3=\mathbf{88}\), split as \(44+44\), with 40 generic and 4 exceptional classes in each parity. The odd Burnside numerator on a sign sheet is \(2048+8\cdot8=2112\), as a check.

For \(b\) central-word probes, each of their \(2^b\) parity buckets has \((32\cdot4^b+4)/3\) classes at \(k=3\). Over one exceptional parent it has \((4^b+2)/3\): there is exactly one fixed address vector, all other orbits have length three. In particular three four-state probes collapse \(64\) to **22**, not to the prior aliquot experiment's 20 reports. This identifies an extra compression beyond just quotienting the tetrahedral rotation. The tournament factor \(288\) here is **not** claimed equal object-by-object to the order-six return-ring atom's \(R_2=288\); they have independent definitions and the latter really is a two-path-cover count.

A dyadic refinement follows directly from the partition sum. For odd \(k\), the one-part term has valuation \(k-1\) in \(E_k\), \(k\) in \(O_k\), and no other term has those valuations, so both are exact. For even \(k\ge4\), the two-part terms cancel in \(O_k-4E_k\), and
\[
 O_k\equiv4E_k\pmod{2^{k+7}} .
\]
For the proof, each term of \(E_k\) with \(c\) parts has valuation at least \(k+c(c-1)-c-(c-1)=k+c^2-3c+1\), since \(2D\ge c(c-1)\) and \(v_2(z_\lambda)=\sum v_2(m_\ell!)\le c-1\). The first available \(c\) after 1 is 3, or after 2 is 4. For \(c\ge4\), the factor \(2^c-4\) adds exactly two further powers. For \(k=3\) the odd count 88 therefore has its exact three trailing binary zeroes. These are low bits forced without a census, not a general exact valuation assertion for even \(k\).

## 3. First-order error in multiplying by all center words

The size-\(2k\) to size-\((2k+1)\) factor is strictly less than \(2^k\) for \(k\ge3\), and its first correction is the single 3-cycle, not a generic symmetry factor:
\[
\begin{aligned}
 E_k &=\frac{2^{k^2-k}}{k!}
 \left(1+\frac{(k)_3}{3}2^{-4k+8}+O(k^6 2^{-8k})\right),\\
 O_k &=\frac{2^{k^2}}{k!}
 \left(1+\frac{(k)_3}{3}2^{-4k+6}+O(k^6 2^{-8k})\right).
\end{aligned}
\]
Here \((k)_3=k(k-1)(k-2)\). To bound the other terms let \(a=k-c\) (an even deficiency), \(d_i=\ell_i-1\). For two nonzero \(d_i,d_j\), \(\gcd(\ell_i,\ell_j)-1\le d_i d_j/2\); if one is zero the difference is zero. Therefore \(D-\binom c2\le (a^2-2a)/4\). The loss relative to the leading \(E_k\) exponent is at least \(a(2k-3a/2-1)\); for \(O_k\) it is larger by \(a\). The type \(a=2\) is \(3,1,\ldots,1\), giving exactly the displayed correction. The types with \(a=4,6\) move at most \(3a/2\) labels, so their multiplicities are at most \(2^a k^{3a/2}\), and they give \(O(k^6 2^{-8k})\) jointly. For \(8\le a\le k/2\) the same multiplicity bound and exponent loss \(\ge a(5k/4-1)\) form a geometric tail of smaller order; for \(a>k/2\) there are at most \(k!\) permutations and the loss exceeds \(k^2/4-k/2\). This proves the expansion. The strict inequality also follows term by term from \(2^c\le2^k\) with a strict contribution from the 3-cycle. It explains why the naive \(12\cdot8=96\) misses by eight.


## 4. The equal-size parity buckets still retain their own counts

In the actual order-six census the two exceptional parents have \((H,R_2)=(9,144)\) and \((45,432)\). The replay finds all twelve classes from their physical orientations; **none** has \(R_2=288\). The old order-six \(R_2=288\) atom really lies outside these twelve, so the two occurrences of 288 cannot be identified by picking an exceptional class.

In central-word parity 0 then 1, the \(H\) values of the two extension orbits over \((9,144)\) are \((99,31)\) and \((9,61)\), with the fixed-word orbit listed first in each case. Over \((45,432)\) they are \((135,159)\) and \((189,141)\). Thus the parity buckets are the same as orbit arrangements, but are *not* the same as Hamiltonian-count buckets. This is a second explicit instance, after the [even/odd central-cut counterexamples](../metagraph_even_odd_center_buckets_20261209/README.md), where the arrangement and the listed scalar counts are different data.

[Replay](replay.cjs) checks the physical Burnside calculation, exceptional parent/child counts, and decimal theorems. The latter give a separate literal occurrence of the three small anchors: in the binary graph of missing addresses, precisely \(1\to2\to4\) is replaced by the shortcut \(1\to4\), with an exact two-coordinate correction to its cycle determinant.
