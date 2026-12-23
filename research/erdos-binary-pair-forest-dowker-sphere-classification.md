# Binary forest projection topology: exactly one sphere or a contractible complex

**Proved.** Let C be a nonempty finite full-active binary tuple support of dimension d>=1 with no two-coordinate K_(2,2) projection. Let X(C) be the simplicial complex on named coordinate-symbol pairs, one (d-1)-simplex per word. Then X(C) is either contractible or homotopy equivalent to exactly one sphere S^(|C|-2). The sphere case is precisely when every word has a private unary symbol. There is a closed Stirling-Pruefer census, and all-alphabet forest supports always collapse to dimension at most d-2 (d>=2). This extends the live three-alphabet topological deficit theorem and the binary compatible-split classification, not a proof of an open Erdős problem.

## 1. Exact nerve on any binary forest support

For each coordinate, its two fiber sets are complementary nonempty shores of a split of C. The absence of K_(2,2) says that for any two splits at least one of the four shore intersections is empty. Call a word essential if some shore is exactly that word. Let L be the set of essential words.

Every inclusion-minimal shore is a singleton. Indeed if A is minimal and x,y in A are distinct, some coordinate separates them. Both of its shores meet A. Compatibility with the split A|A^c forces one shore to lie strictly inside A, contradiction. Consequently every shore contains a member of L.

The nerve K of the cover of X by its word simplices has vertex set C. A nonempty set W of words belongs to K iff the words share some symbol, i.e. iff W lies in a shore. Therefore W fails to be in K iff W meets both shores of every split. By the preceding paragraph this is iff W contains all of L: any hitting set of all shores must include every singleton shore, and L already hits every shore. (L has at least two words, since two opposite shores each have a minimal shore.)

Thus the nerve is exactly
    K = boundary(simplex on L) * simplex on (C minus L).
No unspecified higher intersections remain. If C minus L is nonempty this is a cone; otherwise it is S^(|C|-2). The word simplices and every nonempty intersection are simplices, so the nerve gives the claimed homotopy type. Equivalently use the incidence/Dowker proof on the posets of nonempty faces: common symbols and common words are order-reversing maps; both composites contain their input, giving homotopies to the identity on barycentric subdivisions. This makes the result valid over the integers and not just for a mod-2 calculation.

In particular a binary forest support cannot have two independent homology generators, torsion, or a bouquet of spheres of mixed degrees. The one-hot support in d coordinates has L=C of size d, giving S^(d-2), even though every pair projection is a tree. Add the absent all-zero word and it becomes contractible. More generally adding ANY new word from the natural join of a spherical support makes it contractible immediately: the new word has no private symbol, and the pair projections do not change. For |C|=2 the join can already be just C, so there need not be an available new word.

## 2. All-alphabet upper dimension by elementary collapses

Even without binary alphabets, let d>=2 and assume all pair projections are forests. Any nonempty collection of remaining word facets still has pair forests. If every ridge of every remaining facet were shared by another remaining facet, fix any two coordinates i,j. Every realized projection edge then has another edge at each endpoint: change i alone and change j alone in a word realizing that edge. The nonempty projection graph would have minimum degree at least two, impossible for a finite forest. Hence some facet has a free ridge. Collapse that facet across the ridge and repeat. Lower-dimensional faces left by previous collapses cannot obstruct the freeness of a ridge (its only possible strict cofaces have top dimension). This proves an elementary collapse of X to dimension at most d-2. It also gives a unit pivot elimination for the top simplicial boundary matrix, so it is column-injective and all its Smith factors are 1. In particular top homology vanishes and the highest possible surviving homology group H_(d-2) is free abelian. The binary one-hot example achieves the dimension bound at every d>=2. This extends the three-alphabet graph-collapse proof even when no pair projection is connected.

## 3. Count actual named spherical supports, without counting hidden completions

Let n=|C|>=2. In the spherical case all n words are essential. The distinct compatible splits then determine a unique tree with these n words as labeled leaves and all internal vertices of degree at least three. Here is an elementary construction: choose one leaf r as root, orient each split shore away from r; these shores form a laminar family. Their inclusion tree has the root C and one node for each distinct away shore, with its edge to the smallest strict containing shore. Every nonroot singleton is present by essentiality; every nonsingleton away shore has at least two children since its words have singleton leaves. The largest away shore is C minus r, because r too is essential. Thus the root C represents the leaf r, and internal degrees are at least three. Each tree edge is exactly one distinct split. Conversely any such tree gives compatible splits; using each split at least once yields a spherical support. Duplicate coordinates and complement coordinates are exactly multiple labels on the same edge with independent orientations.

For n>=3 and k internal vertices (1<=k<=n-2), set t=n+k-1, the number of edges. The number of such trees with n numbered leaves is
    T(n,k) = (n+k-2)!/k! [z^(n+k-2)] (exp(z)-1-z)^k.
Indeed label the k internal vertices temporarily. The Pruefer word contains each internal label at least twice and no leaf label, giving the coefficient. Divide by k! because an automorphism fixing all leaves pointwise fixes the tree. For n=2 use T(2,0)=1 and t=1.

Each of the d named coordinate labels must be assigned to an edge, surjectively: t! S(d,t) possibilities, with S a Stirling number of the second kind (zero for t>d). Each coordinate has two orientations. After removing temporary word labels, the exact count of spherical binary forest supports with n words is
    A(d,n) = (2^d/n!) sum_k T(n,k) (n+k-1)! S(d,n+k-1).
The n=2 term is 2^(d-1). For n>=3 it vanishes at n>d and at n=d equals 2^d: only the star with its singleton splits can fit in d coordinates. This counts supports once, not multiple choices of an embedding or sharp completion.

For a fixed sharp binary tree T, the original active support can omit any subset consistent with its pair projections, as in the [peer classification](https://github.com/eliottcassidy2000/math/commit/350a64f7f4f8bdf6719a1e64f142ff290b016975). Among such omissions the only possible spherical support is its leaf set, and it is admissible iff T has no degree-two vertices. The direct count above also handles repeated coordinates, where suppressed edge subdivisions no longer matter.

## 4. Exhaustive independent replay

Enumerate binary word subsets up to d+1 words, rejecting any pair-projection four-cell mask. Require every coordinate active. For every nonempty subset W of each retained support, compare whether it has a common coordinate symbol against whether it contains the essential set L. Exact agreement throughout:
    d | all active supports | sphere counts by n=2,3,... | contractible | nerve tests
    1 | 1     | 1               | 0     | 3
    2 | 6     | 2               | 4     | 34
    3 | 68    | 4,8             | 56    | 716
    4 | 1208  | 8,96,16         | 1088  | 22760
    5 | 29520 | 16,800,800,32  | 27872 | 979696
These agree with the formula; at d5 and n4 the 800 split into 320 from a star with a repeated edge and 480 from the three fully resolved four-leaf topologies. The nerve test needs no homology software: OR and AND of W's bit words decide whether some bit is constant, while singleton fibers give L. The total checks are 1,003,209. Enumeration is over supports, not ordered sequences.

## 5. Connections with three previously distant archive mechanisms

- [S112 phylogenetic ranking inside pairwise comparison](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/04-computation/other_theories_s112.py): instead of a mere parallel between rankings and phylogenies, compatible binary tournament-style comparisons explicitly recover a leaf-labeled tree. Repeated comparisons are named edge labels, not new branch vertices.
- [October three-cuff boundary holonomy](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/pants_boundary_holonomy_20261011b.md): distinguishes actual gluing from boundary counts. Here the smallest three-leaf sphere has a genuine 1-cycle despite pair forests, and four-leaf sphere is a genuine S^2. Unlike the cuff rank-two matrix, top simplicial boundary elimination is integral and primitive.
- [Marked Dowker holonomy and shtuka torsion](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/research/marked-dowker-loops-integral-holonomy-shtuka-definition.md): the incidence/Dowker map is exactly the one used here, but binary pair forests constrain the ordinary unweighted topology to a single sphere or cone. This does not remove arbitrary torsion in externally marked transport; that is an extra register, not a feature of the bare overlap space.
- Live peer [forest bound](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46), binary completion, and three-alphabet collapse show how higher marginal gaps can create higher-degree topology even when every pair is locally acyclic. In a physical tournament/metagraph or prime-gap atlas, one must verify that the named relation actually has the pair-forest condition. The result cannot certify actual prime adjacency or the absolute shtuka by analogy alone.
