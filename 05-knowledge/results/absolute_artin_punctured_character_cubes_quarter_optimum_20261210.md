# Punctured character cubes reach the exact one-anchor quarter bound

December 10, 2026. Extends [Kaczynski's character-cube enlargement](https://github.com/eliottcassidy2000/math/commit/27bc9001ac7cf05a671f09636a70165dd3acf979). Odd-size cubes no longer need to lose half of their source addresses. At sharp total rank for plus-type extraspecial \(G\), \(n\ge5\), a one-anchor coarse chamber with the original parity detector attains central displacement
\[
                             \boxed{\,2^{n-1}+2^{n-2}\,}.
\]
The bound is sharp among glues whose source projection is killed by the same nonzero elementary generator (in particular the protected one-anchor chamber). It is not a global upper bound for arbitrary charts.

## Keep complementary addresses by puncturing their intersection

As in the character-cube construction, choose **all** sources of the nonfixed parity with first bit zero; there are \(2^{n-2}\). Let \(q_1\) be the inactive generator on coordinate one. In the first character block \(\chi(q_1)=1\), make the \(n\)-cube \(B_S\) for each source \(S\): its active character coordinates vary freely, \(\chi(q_1)=1\), and its inactive coordinates on the cyclic suffix \(2,\ldots,n\) get their one-bit look-ahead values from \(S\).

For two distinct noncomplementary suffixes, some place where they agree is followed by one where they disagree, so their cubes are disjoint as before. Complementary suffixes are allowed only when \(n\) is odd. In that case their inactive coordinate sets intersect only at \(q_1\), so their cubes meet in **one affine line** (the shared free coordinate is the active generator at the first site). Each suffix has just one complement. From each involved cube remove an affine three-dimensional subcube containing its intersection line. The resulting sets are disjoint.

The indicator words of the punctured sets and their products with a single active character-coordinate retain both required properties. First, each is a protected binary word: all sums of these words against character coordinates vanish, since the sum of a polynomial of degree at most two vanishes over an affine cube of dimension at least three, on both the original cube and the deleted cube. Second, the weights of these words remain divisible by four (an affine-linear function on either cube has \(0,2^{d-1}\), or \(2^d\) ones). The constant and active coordinate functions remain linearly independent on the puncture complement: more than half of the original cube remains, so a nonzero affine-linear function cannot vanish on it. This uses \(n\ge5\) when puncturing is needed.

Now apply the two half-vector enlargements from the linked construction: first add halves of source indicator words and of the differences between neighbor labels that must represent the same even target, then glue the selected odd sources and all even sinks into this enlarged first block. The stated parity, divisibility and independence conditions are exactly those used to identify the neighbor differences, keep them protected and preserve augmentation zero. The first block has \(2^{2n-1}-2n\) protected dimensions, and using at most \((n+1)2^{n-2}\) labeled words leaves ample room for every unmarked even site. On the enlarged block the anchor \(q_1\) still reads only the pure first augmentation row, outside the graph image; on added halves it has zero difference because their augmentation-zero lifts are all in its rational negative eigenspace within that block. Every other block remains unchanged. Thus the full glue detects the center without furnishing a residual frame.

## No one silent anchor can hold more than a quarter of the cube sources

Write \(N=2^n\). On the full binary cube let \(C_i^+\) add coordinate \(i\) when absent, and \(C_i^-\) remove it when present, and let \(D(v)=\sum(\alpha_i C_i^++\beta_i C_i^-)\) for an elementary direction \(v=(\alpha,\beta)\). The actual parity detector difference on the source half is exactly the source-to-sink restriction of \(D(v)\). The auxiliary operator on the *full* cube also has a sink-to-source restriction. It satisfies the identities
\[
 D(v)^2=q(v)I,\qquad D(v)D(w)+D(w)D(v)=\langle v,w\rangle I
 \quad\text{with }q(v)=\sum_i\alpha_i\beta_i
\]
and the polar symplectic form \(\langle v,w\rangle\). These follow from the add/remove pair identity at the same coordinate and commutation at different coordinates in characteristic two.

If \(q(v)=1\), its source-to-sink restriction is invertible, so there are no silent source directions. For nonzero isotropic \(v\), take a polar partner \(w\) with \(\langle v,w\rangle=1\). Then \(\ker D(v)=\operatorname{im}D(v)\) by the second identity. Also choose \(w'\in v^\perp\) with \(q(w')=1\): the induced quadratic form on \(v^\perp/\langle v\rangle\) is nondegenerate and has positive dimension for \(n\ge2\). The invertible odd operator \(D(w')\) commutes with \(D(v)\), interchanging the parities. Thus the two parity-to-parity ranks of \(D(v)\) agree and sum to \(N/2\). Each has rank \(N/4\), and the silent source space is exactly \(N/4=2^{n-2}\) dimensional.

Hence any glue with one nonzero generator silent on its source projection can carry at most that many source directions, even for non-coordinate subspaces. The punctured construction uses the entire quarter at both parities of \(n\). The limit is a property of the anchor, not the first-dyadic rational rank.
