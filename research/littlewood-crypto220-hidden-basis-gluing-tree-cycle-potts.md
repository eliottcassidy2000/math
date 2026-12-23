# 220: Hidden-basis gluing on trees and cycles gives an exact Potts seam

Source [gluing.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/tex/gluing.tex) and equality excerpt consulted. Its hidden-coin example compares two mutually unbiased bases and shows that two independent spares suppress wrong basis matches. Here we count the exact classical label posterior when the gluing geometry is an arbitrary graph, with no reuse of spare systems. This is an illustrative special-state calculation, not a proof of a new quantum entropy inequality.

Take Q mutually unbiased orthonormal bases in complex dimension D (when they exist). Every node independently chooses a uniform basis label b and a uniform coordinate j within that basis, and prepares enough identical pure spare systems for its incident edges. Each graph edge performs t independent maximally-entangled equality postselections, using fresh spares on its endpoints; one side is conjugated so the overlap comparison is basis independent. For each pair of labels, ignoring the common D^-t normalization factor, its successful postselection weight is 1 for identical basis and coordinate, zero for same basis but different coordinate, and D^-t for different bases. This is the exact source overlap power, with the choices on distinct edges conditionally independent given the labels.

For any fixed basis coloring b of a connected graph G, let cut(b) be the number of edges between different bases and c(b) the number of connected monochromatic components. All coordinates inside each component must agree, and each component gets D possible coordinates independently. Thus the weight after summing coordinates is
D^(c(b)-t cut(b)).
The normalized posterior is obtained by dividing by the sum over all basis colorings. Complete synchronization (all nodes same label and coordinate) has weight QD. This gives a graph-polynomial dictionary between spare comparison and the monochromatic component count.

## Trees

For a tree on n nodes, c(b)=1+cut(b). Put theta=D^(1-t). The weight is D theta^cut(b), precisely a Q-state Potts clock. The total is QD[1+(Q-1)theta]^(n-1), by choosing a root basis and each child basis with one same choice or Q-1 different choices. The exact synchronization probability is
[1+(Q-1)D^(1-t)]^(-(n-1)).
For two nodes Q=2, t=1 gives 1/2 and t=2 gives D/(D+1), as in the source's hidden coin. For Q=D+1, t=2 gives 2^(-(n-1)), so a large palette itself consumes the second spare; t=3 gives (1+1/D)^(-(n-1)) and handles n=o(D).

## Cycles

For a simple cycle on n>=3 nodes, c=1 for cut=0 and c=cut for cut>0. Consequently the mixed-color weight is the cyclic Potts partition with theta above, except that the all-equal basis contribution Q is boosted to QD. Let M have diagonal 1 and other entries theta. Its eigenvalues are 1+(Q-1)theta (once) and 1-theta (multiplicity Q-1). Total weight is exactly
QD + [1+(Q-1)theta]^n + (Q-1)(1-theta)^n - Q.
Synchronization is QD divided by this expression.

At Q=D+1,t=2, theta=1/D. For n fixed, mixed weight is 2^n+(D)(1-1/D)^n-(D+1), so synchronization tends to one as D increases, in stark contrast to the tree's fixed 2^(-(n-1)). More precisely for n=O(log D) the mixed weight is 2^n-n-1+O(n²/D); the synchronization transition occurs near n=2log_2 D, the logarithm of the full QD label count. If 2^n/D² tends to alpha in (0,infty), synchronization tends to 1/(1+alpha). The extra cycle restores the full D factor for the all-same component; unlike a tree, a single different edge cannot close the basis color loop. This is an exact named graph seam even though every elementary pairwise comparison is identical.

Three roots: [unbased circular word recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md), [Witt scalar Smith fibres](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-rank-one-nilpotent-exact-scalar-smith-fibers.md), [Petersen symplectic cut audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207). Peer Euclid's degree-two versus degree-three quantum conditional graph theorem distinguishes connectivity of the comparison graph; the present special-state model shows exactly how an extra cyclic seam changes posterior label synchronization. This is not a result about general arbitrary quantum states or their entropy cone.
