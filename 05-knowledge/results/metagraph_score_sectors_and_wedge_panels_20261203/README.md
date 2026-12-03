# Score-sector rigidity of the tournament tiling metagraph

The metagraph pairs presentations by complementing every free orientation. This note places it inside two successively smaller families of possible colored matchings, computes where the smaller families cease to be rigid, and gives an all-order move theorem.

## 1. A position-by-position conserved quantity

Fix a directed Hamilton path P on labels 0,…,n−1. Let H=K_n−E(P) be the graph of freely orientable pairs. Define the divergence r_i of a tiling to be its free outdegree minus its free indegree at i. The usual tournament outdegree at i is
\[
 d_i=\mathbf 1_{i<n-1} +(\deg_H(i)+r_i)/2.
\]
The endpoints of a line have opposite vectors r and −r, not just compatible sorted score lists. We call {r,−r} its score sector. A path endpoint and an interior vertex have opposite parities of degree in H, so r cannot be zero for n≥3. We use the sign with first nonzero coordinate positive to order ports. If τ is reversal of the chart followed by converse, r(τt)=−rev(r(t)). In particular a blue port is in an anti-palindromic sector.

If positions are forgotten and D_T(z)=∑z^{d_i}, a weaker necessary condition for a line T–U with first/last outdegrees a,b on the T side is
\[
 D_U(z)-z^{n-1}D_T(z^{-1})
   =(z-1)(z^{n-1-a}-z^{n-2-b}).
\]
A nonzero difference identifies both endpoint degrees. For blue lines there is a further useful geometric description: place each reflected pair at its distance in score from the centre (n−1)/2, ignoring the lone fixed vertex at odd n. The blue move moves one pair by one level, except that at even n the middle pair can leave the level configuration unchanged. Indeed a and n−1−a are replaced by n−a and a−1. This is a class-level obstruction, much weaker than the full marked score vector.

## 2. The exact space of score observations and anchored lines

A vector r occurs exactly when its total is zero, r_i≡deg_H(i) mod 2, and
\[
 \left|\sum_{i\in S}r_i\right|\le |\delta_H(S)|\quad(S\subseteq V).
\]
Necessity sums the divergence across a cut. For sufficiency put p_i=(r_i+deg_H(i))/2. Choose one endpoint as tail for each free edge by a bipartite matching with p_i copies of vertex i. Hall holds: the inequality for S implies ∑_{i∈S}p_i≥e_H(S), so any collection of edges has enough tail slots in the union of its endpoints. The totals agree. The multiplicity is exactly the coefficient of ∏x_i^{p_i} in ∏_{ij∈H}(x_i+x_j). If a cut is tight, every crossing free edge is forced in the same direction and multiplicities factor into the two induced graphs after subtracting the forced contributions. This characterizes the available score sectors, not the class labels attached to their ports.

A score fixes the entire chart if and only if the free orientation is acyclic. A directed cycle can be reversed with no divergence change; conversely the arcs on which two orientations with the same divergence disagree form an Eulerian directed subgraph in either orientation, so contain a directed cycle. Hence the number of lines uniquely anchored by their score sector is
\[
 \frac12\sum_{k=0}^{\lfloor n/2\rfloor}(-1)^k\binom{n-k}{k}(n-k)!.
\]
More generally fix the arcs of a spanning tree F instead of a Hamilton path. The same formula works with its matching numbers m_k(F) in place of the binomial. In the complement of a tree, each color class has size at most two, and the pairs of equal-colored vertices form a matching of F. Thus its chromatic polynomial is ∑m_k(F)(x)_{n-k}, where the last factor is a falling factorial. Its evaluation at −1 counts acyclic orientations up to sign by [Stanley](https://math.mit.edu/~rstan/pubs/pubfiles/18.pdf). Divide by two because complement reverses a nonempty free orientation and each singleton sector has just the two opposite signed ports.

| n | All original lines | Anchored from score alone |
|---:|---:|---:|
| 3 | 1 | 1 |
| 4 | 4 | 4 |
| 5 | 32 | 21 |
| 6 | 512 | 129 |
| 7 | 16384 | 912 |
| 8 | 1048576 | 7332 |

## 3. Why precisely triangle and square switches?

All marked orientations in a score fibre are connected by reversal of directed chordless cycles of H. Peel directed cycles off the Eulerian disagreement subgraph. For a cycle with a chord in H, the direction of the chord closes one of the two directed paths around the cycle. Reverse the resulting smaller cycle, then reverse the other one, restoring the chord and accomplishing the original move. Induct on cycle length. In a tree complement, an induced cycle of length k≥5 would force its complementary induced subgraph in the tree to be (k−3)-regular, hence contain a cycle. So triangles and induced squares suffice. This argument is on marked tilings; intermediate orientations are not required to stay blue.

An induced square is precisely an induced pair of disjoint edges of F. For a path there are binom(n−2,3) triangle templates and binom(n−3,2) square templates (the latter from two path edges whose start positions differ by at least three). For general spanning trees, **triangles suffice in every fibre exactly when the tree has diameter at most three**. To prove necessity, a path of length four in the tree supplies two end edges inducing a disjoint pair. In the free complement this is a square; orient all its crossing edges toward the outside, obtaining a tight cut, and choose a directed square inside. The two cyclic orientations inside are the only balanced orientations of that square and cannot be joined by triangle moves. For sufficiency any two disjoint edges of a tree of diameter at most three either induce a path on their four endpoints or cannot be an induced disjoint pair: if their nearest endpoints had distance at least two, the tree would have a path of length at least four. Then no induced square occurs in H.

## 4. Exactly what score and color know about the blue graph

Keep the observed class labels and r of the ports, but allow arbitrary alternative blue matchings within each score sector. The possible edge counts within a sector are exactly the nonnegative integer matrices with the given positive-side and negative-side class margins: expand rows and columns to individual ports and match. The contributions from different sectors add independently. A sector forces its class arrangement exactly when at least one sign side has only one class label; otherwise choosing two matches whose respective class labels differ and cross-matching gives a different class adjacency. Such a pair exists in every matching when both sides have multiple labels: if two matches differ at the first endpoint but not at the second, compare them with a match having a different second endpoint.

This analysis exhausts all abstract color-and-score-preserving blue rewires. All blue class arrangements are forced through n=5, although the sorted score polynomial does **not** reject the earlier size-five rewire. At n=6 four score sectors permit alternative adjacency. For example, at r=(0,1,−1,1,−1,0), the representatives born from free masks 108 and 725 connect the least class masks 28–68 and 40–28. Crossing gives 28–28 and 40–68. This preserves the entire marked score data, including the class margins of the sector, but changes the number of blue loops. The n=7 census finds 29 such sectors.

For black matchings there are additional reflection constraints. If rev(r)≠±r, matching on one sector determines matching on the reflected sector. If rev(r)=−r, match the free τ-orbits on each sign side and choose their two-point alignments. If rev(r)=r, identify the negative ports with the positive ports using τ. An allowed matching becomes a fixed-point-free involution there, because equivariance makes it involutive and τφ has no fixed point. These are statements about the abstract score-labelled port superset, before checking the actual tiling bits.

## 5. Local measurements at the first ambiguous orders

Add complement-invariant local comparisons: a wedge bit says whether two free arcs at their shared vertex both enter or both leave, or instead one enters and one leaves. All wedges give the free orientation up to reversal (the line graph of H is connected for the path chart, with the single-edge case trivial). A small panel often suffices at a fixed order. To certify that a panel forces the blue arrangement, it is enough and necessary that it separate every pair of same-sector blue lines whose positive and negative class labels both differ. Otherwise such lines can be crossed. These finite obligations form an ordinary hitting-set problem; the script tests all tighter panels using exhaustive branching with coverage bounds.

Under these conventions the minimum fixed panel has 0, 2, 5, and 6 wedges at orders 5, 6, 7, and 8. At six one can use the edge pairs (04,24) and (02,03). At seven one can use (03,06), (05,25), (02,04), (03,05), (03,13). At eight, with 11,450 conflicting line pairs collapsing to 219 distinct sign tests, one optimum is (03,04), (13,14), (06,26), (24,25), (02,05), (03,06). Taking just the directed-cycle indicator at every triple with three free edges fails: at six it leaves a wrong rewire between tilings 366 and 955 (lexicographic free masks, 1=forward); at seven there are 32 unresolved conflicting pairs and at eight there are 53. This distinguishes detecting triangles from observing their local orientation pattern. The audit also checks by exhaustive union–find through n=7 that triangle/square reversal components equal score fibres.

The distinction matters: the score-preserving circuit graph classifies the ambiguity of the *observation*. It is not the same operation as matching a tiling to its full free complement. The latter chooses the real edge out of the integer-margin family. The wedge tests recover that choice in these checked sizes, without classifying all higher metagraphs.
