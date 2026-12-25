# The order-four Cayley chart has a unique two-sheet dyadic repair

The [odd-prime centralizer and dyadic one-lattice obstruction](https://github.com/eliottcassidy2000/each-problem/commit/9cec6213b4c3702a43ab2f7c7568a60ac8b554d8) asked whether a ramified chain restores the literal order four. It does, with exactly two lattice sheets and an explicit finite residue-orbit census.

Let K=Q_2(i), O=Z_2[i], π=1+i. Identify K with Q_2² using 1,i. Multiplication by π has matrix
    A=[[1,−1],[1,1]],  det A=2, trace A=2.
It defines a projective order-four map because π²=2i and π⁴=−4. Let L0=O, L1=πO. Then
    L0 ⊃ L1 ⊃ 2L0,    [L0:L1]=[L1:2L0]=2.
Multiplication by π sends L0 to L1 and L1 to 2L0; modulo scalar lattice homothety it swaps the two edge vertices. In vector bases (1,i) for L0 and (π,iπ) for L1 the first transition is the identity on coordinates; the second, after division by 2 to return to L0, is multiplication by i,
    J=[[0,−1],[1,0]].
Thus the two-sheet transition is (0,[v])→(1,[v]), (1,[v])→(0,[Jv]). It restores integral unit-determinant transport between the correct sheets, rather than falsely demanding one invariant lattice.

## Uniqueness and minimality

Every exact order-four element of PGL₂(Q₂) has trace²/det=2 (its eigenvalue ratio is a primitive fourth root of unity). Scale its representative to trace 2, determinant 2, possible since trace nonzero. Its characteristic polynomial is t²−2t+2, irreducible over Q₂, so it is conjugate to the displayed multiplication operator. No lattice homothety class is fixed: an integral unit-determinant representative would have trace² of valuation 1, impossible in Q₂.

In fact the two classes above are the *only classes fixed by A²*. If a full Z₂ lattice L satisfies A² L homothetic to L, then A²=2i and i has unit norm, so iL=L (the scalar homothety factor must have valuation zero by comparing covolumes). Thus L is an O-submodule of K, hence a fractional ideal of O.

Here is an elementary proof of the needed DVR property. For a+bi∈O, if a+b is odd then its norm a²+b² is odd and its inverse lies in O. Otherwise division by π gives ((a+b)+(b−a)i)/2∈O; the norm valuation drops by one at each such division. Every nonzero element of O is therefore π^k times a unit. The same is true over K with integer k after clearing a power of 2. Any full O-stable lattice, being bounded above and below by scalar multiples of O, has an element of minimal norm valuation; multiplication by units inside O and the divisibility just proved imply L=π^kO. Up to Q₂-scalar homothety, k has exactly two classes, because π² is 2 times a unit. Hence the invariant edge is unique (after conjugacy), and two sheets are minimal. This also gives its literal lattice-chain interpretation without needing abstract tree theory.

## Orbit counts at every binary precision

On each sheet use the projective line over Z/2^r, i.e. primitive vectors modulo multiplication by units, of size 3·2^(r−1) for r≥1. The chain action swaps sheets and its square acts as J on each sheet.

At r=1, J fixes exactly one projective point, [1:1], and swaps [1:0] and [0:1]. Across both sheets the action therefore has one 2-cycle and one 4-cycle (total six points). At r≥2 there is no fixed projective point of J: Jv=λv with v primitive would imply λ²=−1 mod 2^r, impossible already mod4. Consequently all orbits are four-cycles; there are exactly 3·2^(r−2) of them. The chart retains the order-four action rather than just an involutive residue shadow.

Exact replay in principle: enumerate primitive pairs mod2^r and quotient each by multiplication by the odd units; connect the two sheets by identity and J respectively. The algebraic fixed-point test already gives the all-r count.

## Connections

- [Single-lattice trace obstruction](https://github.com/eliottcassidy2000/each-problem/commit/9cec6213b4c3702a43ab2f7c7568a60ac8b554d8): determinant valuation is the precise obstruction and the chain absorbs it by one intermediate lattice.
- [Punctured dyadic kernel](https://github.com/eliottcassidy2000/math/blob/ab9b061e903d847a24d3eb38e3284c4d12dc4585/05-knowledge/results/riemann_dyadic_axis_kernel_puncturing_20261210.md): compare lost single-sheet data with an explicit additional sheet.
- [Cayley rapidity](https://github.com/eliottcassidy2000/math/commit/2be513d3d3b3aab90b85c76af0f7b88f3f681872): genuine chart change preserves the action only when its actual lattice is transported.
- [Absolute-shtuka joint place register](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f749bf25c52f888fd16e4749e2c6310249ae68e2): this is a small exact local model of retaining a lattice modification rather than just its scalar valuation; not a global shtuka construction.

The two-sheet chart does not turn the order-four action into a single integral rational generator, and does not prove a Fermat-prime cutoff or the existence of an absolute shtuka.
