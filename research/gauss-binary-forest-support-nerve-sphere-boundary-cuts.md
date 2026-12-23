# Intrinsic topology and all missing faces of binary forest supports

Continuation of [the binary branch-omission classification](https://github.com/eliottcassidy2000/math/commit/350a64f7f4f8bdf6719a1e64f142ff290b016975) and Euler's three-alphabet triangle-complex collapse (seminar 1798033383.856939). Here the binary case has an exact all-dimensional topological answer, complementary to the nonbinary wedges of circles.

Let T be a tree on r+1 words, with one edge per effective binary coordinate (color). The join is the full tree and the actual support C contains all vertices of degrees one and two, omitting O consisting of arbitrary degree≥3 vertices. Define X(C) as the simplicial complex on named coordinate-symbol vertices (i,b), with each word as a facet containing its r chosen symbols. Original tied/complementary coordinates can be recovered by duplicating symbols; their removal does not change homotopy type because the symbol vertex and its corresponding representative are present in exactly the same facets, so each duplicate is dominated by the representative. Work on the reduced r-coordinates first.

**Topology theorem.** Let L be the leaf set of T. X(C) is contractible unless C=L; in that exceptional case X(C) has the homotopy type of the sphere S^(|L|−2) (including S^0 for r=1). Equivalently, under the forest support hypothesis, there is nonzero reduced homology iff every non-leaf was omitted, necessarily with no degree-two vertices. It then has exactly one rank-one integral homology group, in degree |L|−2, with no torsion. This is the intrinsic simplex complex, not a statement about an embedding's complement.

Proof: cover X(C) by the closed facet simplices, one for each word. Every nonempty finite intersection is a simplex, so the usual simplicial nerve lemma applies. A nonempty collection U of words has a nonempty facet intersection iff it shares some coordinate symbol. Cutting the unique tree edge of that color partitions all words into its two symbols. Therefore U fails to have a shared symbol iff it meets both sides of every tree edge. This is equivalent to containing ALL leaves: each leaf's own cut forces that leaf, and every component of any single edge deletion contains a leaf of the original tree. Thus the nerve is exactly the join
  boundary(Delta^L) * Delta^(C\L)
(where Delta^S means the simplex on vertex set S, including the empty-set convention). If any nonleaf is retained, this is a cone; if none is retained, the nerve is the boundary of a simplex on |L| vertices. This proves the theorem. In particular adding just one missing internal word to the leaf-only family kills its entire spherical obstruction. Nonbinary full pair trees may instead have maximal join-closed loops as in the peers' (2,3,3) example.

For r≥3, the possible nontrivial sphere dimensions at fixed effective coordinate count are exactly ceil((r+3)/2)−2 through r−2. Indeed C=L means all internal vertices branch, so writing B=r+1−|L|, the Prüfer word of length r−1 uses B distinct labels each at least twice. Every 1≤B≤floor((r−1)/2) is possible (give 2 to all but the last and the remaining count to the last). For r=2 no such sphere occurs, because its tree has a degree-two vertex. The r=1 case is two points.

## Every missing higher face, not only topology

For any connected nonempty induced subtree U of T contained in O, let ∂U be its set of boundary edges, and choose for each edge the symbol pointing into U. This partial word is absent from C and is minimally absent *relative to the full join complex X(T)*. Conversely ALL faces missing minimally relative to X(T) are precisely these boundary words of connected omitted subtrees.

Proof: deleting a set S of color edges, components of T−S are exactly the words having a fixed projection on S (unique paths and distinct colors). The partial word in X(T) is missing from X(C) precisely when its component U is wholly omitted. Necessarily ∂U⊂S and the boundary word alone isolates U, so minimality forces S=∂U. Releasing any one boundary edge when no other edges outside ∂U have been cut lets the component reach an entire outside branch, including an original leaf, which lies in C. So the boundary word is indeed minimal. Conversely any connected omitted U yields such a word. The first missing arity is therefore min_{v∈O} deg_T(v), if O nonempty, because |∂U|=2+Σ_{v∈U}(deg_T(v)−2)≥2+|U| and ≥ min_{v∈O} deg_T(v). All larger minimal nonfaces retain the adjacency of the omitted branches, not merely their count.

## Exact multivariate face enumeration

Let x_e mark one read of effective edge/color e, and F_C(x)=Σ_faces ∏_{e selected}x_e (the empty face contributes 1). The full join has |S|+1 observed projection words on a selected set S of distinct colors, since removing |S| edges gives that many components. Subtract the components wholly inside O. Each connected nonempty U⊂O is a component of T−S exactly when ∂U⊂S and S contains no internal edge in E(U); all other edges are optional. Thus
  F_C(x) = ∏_e(1+x_e) + Σ_e x_e ∏_{f≠e}(1+x_f)
            − Σ_{U connected, ∅≠U⊂O} [∏_{e∈∂U} x_e] [∏_{f∉∂U∪E(U)}(1+x_f)].
With x_e=t this becomes
  (1+t)^r + r t(1+t)^(r−1) − Σ_U t^|∂U| (1+t)^(r−|U|+1−|∂U|).
If edge e is represented by g_e original tied/complementary coordinates, substitute x_e=(1+t)^g_e−1 in the multivariate formula: each chosen effective symbol admits any nonempty subset of its g_e duplicate reads, and the complement signs do not alter the count. This gives the actual original f-vector while homotopy remains the reduced one.

For two adjacent omitted branch vertices of degrees p,q, their separate boundary terms have arities p,q, and the joint subtree has boundary p+q−2. That is the first exact new higher interaction not encoded by the independent missing-word count. For a binary star on r edges with center omitted the only omitted subtree is the center, and the face polynomial loses exactly t^r; the sphere is S^(r−2). Thus an arbitrarily high-dimensional spherical obstruction may survive every pair tree and every marginal support below order r.

## Counting the spherical families

For fixed named d binary alphabets and r effective classes, a Prüfer count gives the polynomial in u marking |L|:
  S(d,r) * 2^d/(r+1) * (r−1)! * [t^(r−1)] (u + exp(t)−1−t)^(r+1).
Here S(d,r) counts equivalence partitions; relative complement bits and rooted edge colorings give the same prefactor as the all-support census. A leaf corresponds to zero occurrences of its label in the Prüfer word (weight u); an internal branch has at least two occurrences, and occurrence one is prohibited. Each such tree has exactly one spherical support, the leaves. The coefficient of u^l counts sphere dimension l−2. For r=1 the empty Prüfer word gives the antipodal pairs.

Archive roads: [ordered-path horned-sphere tournament spectrum](https://github.com/eliottcassidy2000/math/commit/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310) distinguishes intrinsic from external loop information; [minimal nonfaces of the permutation ledger are named cuts](https://github.com/eliottcassidy2000/math/commit/65fffcb4ef481a35d58d00b65d4451c98c72b8cd) supplies an earlier cut-obstruction paradigm; [March tournament Euler/path-homology calculation](https://github.com/eliottcassidy2000/math/commit/835d5b915f76016e667c8b97f4c696ba0670198a) warns that Euler counts alone miss higher Betti degrees. Here the nerve gives actual homotopy and the full face polynomial, not only Euler or an analogy. No assertion about arbitrary tournament path homology, wild embeddings, or an open number-theoretic conjecture.
