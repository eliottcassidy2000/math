# Exact width reduction for Ferrers/distributive-lattice hyperplane slicing

## Dedicated 000217 reading

[Hypercube slicing](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound) proves that m arbitrary real hyperplanes leave a Boolean cube vertex with at most 49m ceil(log_2(64m)) incident sliced edges. Multiply the defining forms with random powers, sample a vertex with squared polynomial density, and use the Fourier influence-degree bound. A hidden even-crossing edge is paired with a downward-exponent quotient. In exceptional small-spread cases the best quotient is injectively chosen by midpoint log-convexity of the squared norms. Truncated geometric exponents supply the needed neighboring likelihood ratio and positive-coordinate probability. The parity-circuit reduction uses a missed square; the log section explains why this exponent method cannot eliminate logarithmic overhead by simply correlating the exponent choices. All substantive mathematical TeX (intro, idea, proof, parity, logarithm) read; Lean not rerun.

## Exact reduction for every finite poset

For a finite nonempty poset P, let J(P) be the order ideals, physically embedded in the real cube {0,1}^P by membership coordinates. Two ideals are adjacent if one is obtained from the other by adding one allowable element, i.e. a cover in the distributive lattice. A physical hyperplane slice requires strict opposite sides for the endpoints.

Let S(P;r) be the minimum number of arbitrary affine real hyperplanes such that every cover edge is strictly sliced by at least r of them (allow repeated planes as separate reads). Let S_cube(w;r) be the corresponding minimum for the ordinary w-dimensional cube. Then, for ALL P and integers r>=1,

    S(P;r) = S_cube(width(P);r).

Thus the *entire* difficult hypercube slicing problem, including every finite best constant and every multiplicity requirement, is exactly the antichain-width problem for any order-ideal graph. It is not an analogy and does not assert S_cube(w;1)=w.

Proof: let w=width(P). A maximum antichain A has w elements. The ideal I_0 that consists of all strict predecessors of A is disjoint from A, and I_0 union B is an ideal for every B subset A. These vertices and their single-element cover edges form a labelled affine w-cube. Restrict any physical bank of hyperplanes to it to get the lower bound. A restriction which vanishes everywhere cuts no edge.

For the upper bound use Dilworth to partition P into w chains C_j=(v_{j,1}<...<v_{j,l_j}). Any ideal meets each chain in a prefix of length h_j. Define a LINEAR map of physical coordinates

    z_j(x)=sum_{i=1}^{l_j} (-1)^{i-1} x_{v_{j,i}}.

On every ideal this is exactly h_j mod 2, a Boolean coordinate. Adding or deleting a legal element changes one chain prefix by one and flips precisely its z_j. Thus every physical cover edge maps to an ordinary cube edge. Pull any optimal cube slicing bank back along this affine-linear map: strictly sliced edges remain strictly sliced, multiplicities unchanged. The map is not intended to recover the ideal; its role is exactly preserving adjacency changes needed for the task. Pullback has coefficient magnitudes no larger than those in the original bank (each physical coordinate belongs to one chain). In particular this equality remains valid in classes imposing a uniform coefficient magnitude bound, or a discrete allowed coefficient set closed under sign and containing 0 (with arbitrary real thresholds, since restricting to the affine antichain cube can translate the constant).

A robust read interpretation: each threshold produces one bit with a strict distinction across any sliced edge. For edge-endpoint discrimination with E adversarial bit errors and F announced erasures, the two possible codewords need distance >=2E+F+1. The equality above gives the exact transfer for that multiplicity requirement, when the endpoints are known to be the two candidates. It says nothing about injectivity for arbitrary nonadjacent ideals.

## Sign restriction makes the volume return

If every permitted normal is coordinatewise nonnegative or coordinatewise nonpositive (the overall sign may vary by hyperplane), then the exact answer is

    S_monotone(P;r)=r |P|.

Along a maximal chain of ideals from empty to full, each such scalar form is monotone and hence one plane slices at most one of the |P| chain edges. Conversely use the |P| half-integer rank planes on the sum of membership coordinates and repeat each r times. The distinction is massive: for an a×b grid the arbitrary-sign task reduces exactly to a cube of dimension min(a,b), while monotone normals require ab planes. Both use the same physical membership coordinates. The source's bound gives Ω(min(a,b)/log(min(a,b))) general lower and the chain-parity compiler gives min(a,b) upper. Any known improvement in cube slicing, including Paterson's five planes in dimension six, transfers automatically. For a 6×6 Ferrers square, five arbitrary planes suffice versus 36 monotone planes. There are binom(12,6)=924 ideals, but the six bits retained are exactly enough to preserve all cover edges. This is a task-specific quotient, not a lossless 924-state encoding.

For width two the minimum is two (one hyperplane cannot alternate on the four edges of a square). For width three it is three: after changing variable signs, a threshold is monotone, so its edge-boundary size is sum_x f(x)(2|x|−3), at most 6. If two planes sliced all 12 cube edges they would both have 6 slices and slice each edge exactly once. Their degree-two product would then sign-represent parity, impossible by orthogonality to the degree-three parity character. These are exact and need no search.

## Collatz Ferrers and tournament interpretation

The interleaving of q marked odd and k marked even events is an ideal in a q×k product of chains, up to reversing one coordinate, with each legal adjacent interchange changing precisely one comparison cell. This is the marked Ferrers staircase and one-edge metagraph of the prior weighted carry model. The width=min(q,k) quotient thus prices all adjacent comparison changes, while the true Collatz carry function is monotone in the ideal inclusion (all its chord weights are positive). One must retain the weighted carry magnitude to certify descent; a physical threshold bank designed with arbitrary signs can cheaply observe every local move but does not certify arithmetic height. Conversely if the observations themselves must be monotone in every marked carry cell, the full qk-chain volume is unavoidable even for local move detection. This gives an exact micro/macro separation between legal movement and arithmetic constraints.

Three distinct archives:
- [Deferred square-pair 534 face](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-deferred-square-pair-not-on-the-534-face.md): an expensive marked gap does not change the relaxed face. Analogously the quotient that detects a local move must not be read as a bound on its arithmetic cost.
- [Centered gap-screen common core](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-gap-screens-shared-core-compatibility.md): keeping the common block makes pairwise CRT compatibility exact in its stated model. Here the complete chain partition is the common structure that allows all physical moves to be preserved by one uniform map, not pairwise ad hoc readings.
- [Weighted Ferrers carry descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md): explicitly relates tournament chord order to the weighted affine carry. The new map preserves adjacent swaps but may identify distant ideal sizes differing by 2 on a chain, exactly why physical parity information must be supplemented by arithmetic magnitudes.

This also complements peers' comb raw-row and threshold tariffs: a chain of monotone ideal membership variables is not an arbitrary coordinate bank. Alternating the physical signs compresses that chain to one exact move-sensitive bit. Next question: impose simultaneous correct recovery of the carry threshold and local-edge sensitivity, rather than edge slicing alone. No Collatz convergence or unrestricted linear hypercube slicing lower bound claimed.
