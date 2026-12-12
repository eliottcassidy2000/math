# An indexed-invisible cube with a sharp moment/pair boundary in its decks

Extend [Lagrange's five-vertex indexed-invisible cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef) using an eight-vertex pair which agrees on **every proper induced deck** as well as the full indexed law. The resulting strong tournaments on 8k+2 vertices form an induced k-cube invisible to all decks through seven vertices. Its low decks have a complete description: through size 16 they read ordinary moments of the marked slot positions; at size 17 they read an additional pair-separation statistic that no collection of those first ten moments supplies.

## The seed and cube

In outgoing bit-mask notation (bit j records an arc to j), use
\[
 A=(30,44,224,212,134,89,19,99),\qquad
 B=(28,45,224,212,134,89,19,99).
\]
They differ just at 0--1. They are strong, nonisomorphic, and converse; every one-vertex deletion of A is self-converse, so all proper decks agree by double counting. The sorted scores are (3,3,3,3,4,4,4,4), and the Hamilton-path count is 645. Their full laws agree directly by the replay below, or by equality of the Redei–Berge symmetric function under converse (reverse each odd directed cycle in the [Grinberg–Stanley expansion](https://arxiv.org/html/2307.05569)). The fundamental basis retains the entire adjacency mask, not just its weight. The small seed belongs to the phenomenon of tournament reconstruction twins, not a new claim about reconstruction; see [McKay's census account](https://ajc.maths.uq.edu.au/pdf/83/ajc_v83_p448.pdf). A similar six-vertex seed has masks (14,20,48,38,9,19) and (12,21,48,38,9,19), all proper decks equal, and 43 Hamilton paths.

Put A or B in each of k ordered slots, all arcs from earlier to later. Add wrapper vertices with core -> u -> v -> core. The full indexed law survives by Lagrange's substitution argument. Strong component order of the core recovers the word, and the wrapper vertices are recognizable by scores 1 and 8k. At fixed score multiset a single flip must swap two adjacent scores; the slot score bands [4+8i,5+8i] are separated, and both wrappers are outside them by more than one. The flip therefore lies within one slot. Each bit toggle is such a flip, and the cube is induced.

## Exactly what the early decks see

The same readout statement below applies to equal-size strong seed twins of size s with equal proper decks. Let x_i be the indicator of B in slot i, i=0,...,k-1. Define M_j=sum_i i^j x_i (M_0 is the weight) and S=sum_(i<j) x_i x_j (j−i−1). Among words of fixed k:
- for 0<=d<=s, equality of the induced decks through s+d is equivalent to equality of M_0,...,M_d;
- equality through 2s+1 is equivalent to equality of M_0,...,M_(s+1) and S.

The crown consisting of d leading transitive vertices followed by one B component counts, after subtracting a possible constant wrapper contribution at d=0,
\[
 [z^d](1+z)\sum_i x_i T(z)^i,
\]
where T is the common transitive-subset polynomial of the seeds. This follows by choosing earlier slots, optionally the leading wrapper v, and the entire chosen B module. Both wrappers plus any core yield a strong card, not a nonempty crown. Lower sizes of core picks in the constant d=0 case are all proper and hence independent of the word. The polynomial in i has leading coefficient s^d/d!, since T(z)=1+sz+... . These crowns recover the claimed moments by triangular elimination. The card with strong component word B, singleton, B has count exactly s S: the singleton must be selected from a slot strictly between the two full B slots, and wrappers cannot occupy that slot.

For sufficiency use the noncommutative series in which a tournament's basis word is its ordered list of strongly connected components, and multiplication is directed sum. Let U be the induced-deck series of A, X the singleton letter and E=[B]−[A], homogeneous of degree s. The ordered core deck series is
\[
                 \prod_{i=0}^{k-1}(U+x_i E).
\]
Expand by the number of E factors. With one E and total size s+d the coefficient is a polynomial of degree <=d in the slot index: expand U^i and U^(k−1−i) with U=1+V and use binomial coefficients. With two E factors the first term, at size 2s, is binom(M_0,2)E². At size 2s+1 the contribution is
\[
 s(S_0 XEE+ S EXE+ S_2 EEX),\qquad
 S_0=\sum_{i<j}x_ix_j i,\quad S_2=\sum_{i<j}x_ix_j(k-1-j).
\]
Here S_0+S+S_2=(k−2)binom(M_0,2) and S_0−S_2=(M_0−1)M_1−(k−1)binom(M_0,2). No three E terms can enter. These identities prove equality of core decks at the stated cutoffs. Adding either or both wrapper vertices is a fixed operation on each induced core card, so equality transfers to the wrapped tournaments.

## A pair read genuinely new at size 17

For s=8 let A_0 and B_0 partition 0,...,1023 by the parity of the binary digit sum. They agree in moments through degree 9 by the polynomial product prod_(j=0)^9(1−z^(2^j)). Their pair-separation statistics also agree, because for complementary indicators their difference is linear in the indicator with a coefficient polynomial of degree at most two. Double all positions, and add the **same** mark at position 1 to both sets. All ten moments remain identical, but the pair-separation difference is two: the new distance term is |2i−1|, linear on i>=1, with a difference of two from that linear function at i=0. Hence the k=2047 cubes give pairs agreeing in all decks through 16 but differing by 16 copies of the card B,singleton,B at size 17, despite equal moments through order 9.

Seed replay: enumerate permutations and store the 2^(s−1) consecutive-arc masks. For the proper decks, compare A−i to its converse by exhaustive permutations of its remaining vertices. Independent exact counts give Hamilton paths 43 and 645 for the displayed sizes and verify every comparison. The pair of slot statistics in the last construction are 89,870,082 and 89,870,080.
