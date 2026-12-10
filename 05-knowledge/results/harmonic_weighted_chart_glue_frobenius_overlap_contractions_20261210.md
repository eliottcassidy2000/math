# Weighted chart gluing: Frobenius lifts are strict overlap-depth contractions

December 10, 2026. [Gauss's two-chart cyclotomic glue](cyclotomic_norm_glue_frobenius_lift_classification_20261210.md) has two lifts and one divided difference. The [earlier prime-by-prime forest criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796855245499679) suggests the right definition for many charts: use the entire network of integral overlaps, not a single uniform depth. In this model Frobenius need not collapse immediately, but its precise effect is a strict contraction on the tree of overlap depths. A set of divided-difference readings reconstructs the missing information exactly.

Let O be the ring of integers of a finite unramified extension of Q_p, with residue Frobenius lift σ. Take a finite connected graph of m charts with a positive integer depth n_e on each edge. Glue by the ring
    A = {a∈O^m : a_u≡a_v mod p^(n_e) for every edge e=uv}.
For i≠j put L(i,j)=max_paths min_edges n_e on a path joining i,j, and L(i,i)=∞. This is an integral overlap depth, with deeper meaning closer. It is intrinsic to A: L(i,j) is the largest n for which all differences a_i−a_j are divisible by p^n.

## Exact coordinates and the special fibre

Choose any maximum spanning tree with edge weights n_e. Its path between every two charts realizes L(i,j): adding a non-tree edge makes a cycle, and replacing a lower-weight path edge by that edge would contradict maximality. Thus the tree edge congruences imply all the others. Root the tree. The exact O-module coordinates of A are a_root and, for each edge e oriented u→v from parent to child,
    d_e(a)=(a_v−a_u)/p^(n_e).
To invert, accumulate the marked differences p^(n_e)d_e along the rooted paths. In particular an edge of minimum weight on the tree path between two marks gives a basis element p^(n_e) times the indicator of its descendant subtree that witnesses the exact depth.

The diagonal embeds O, and the remaining basis vectors are the subtree indicators multiplied by p^(n_e). The products of any two nonconstant basis vectors vanish mod pA: disjoint subtrees give zero, and nested subtrees give the deeper basis vector times the first subtree's positive power of p. Therefore
    A/pA = k ⊕ N,      N²=0,      dim_k N=m−1,
where k=O/pO. Special-fibre Frobenius retains only the p-th power of the diagonal coordinate.

## Classification of actual Frobenius lifts

Every Z_p-algebra endomorphism on the generic product K^m selects, at each target coordinate i, one source coordinate f(i) and an unramified field automorphism. If it lifts special-fibre Frobenius, the automorphism at every coordinate must be σ: just test diagonal elements and reduce in the normalization. Thus the only candidates are
    F_f(a)_i=σ(a_(f(i))).
The marked differences make the exact condition transparent. To lift Frobenius, the normalized output difference at every tree edge uv of level n_e must always vanish mod p. This holds if and only if
    L(f(u),f(v)) ≥ n_e+1
for every tree edge (and equal source choices are allowed). It is equivalent, by taking paths, to
    L(f(i),f(j)) > L(i,j)      whenever i≠j.
This condition first preserves the integral congruences, and then annihilates the nilpotent coordinates mod p as required. The witness basis element above proves necessity at each edge; it is not enough to check just the reduced overlap.

Consequently after at most H iterations, where H is the number of distinct finite pair depths, every lift becomes a single marked evaluation followed by σ^H. Whenever two images are distinct, their depth must strictly increase at each application, and there are only H finite depths. The bound is sharp: use the chain 0,…,H with successive edge depths 1,…,H and f(i)=min(i+1,H). At uniform depth H=1, every lift is a constant selection, recovering the known two-chart classification. On a three-chart path with depths 1,2 there are five lifts: three selections onto one mark, and two nonconstant contractions whose images are the deeper pair. Thus immediate collapse is not a general rule when the overlap has multiple scales.

There is a finite count without scanning all m^m maps. If P_i partitions the charts into clusters of depth at least the i-th distinct level, with P_1 the whole chart set and P_(H+1) the singletons, then a lift maps every P_i-cluster into a P_(i+1)-cluster. For a fixed target choice D for a domain cluster C, multiply the counts over domain children of C; for each child sum over target children of D. The recursion ends when D is a singleton. This is equivalent to the pair-depth condition even for repeated equal levels.

## The complete comparison bank

The constant lifts F_v(a)=σ(a_v) (viewed diagonally) give a divided difference on each tree edge:
    Δ_e(a)=(F_v(a)−F_u(a))/p^(n_e)=σ(d_e(a)).
Along with one root evaluation these reconstruct the entire integral tuple, with no rationalization or loss of congruence depth. The exact product rule is
    Δ_e(ab)=F_u(a)Δ_e(b)+F_u(b)Δ_e(a)+p^(n_e)Δ_e(a)Δ_e(b).
Reducing each difference before dividing would read zero. Dividing first gives m−1 independent Frobenius-twisted derivations on N, so no smaller scalar linear bank could read the full defect after the diagonal is retained. Reversing an edge negates its derivation, harmless at p=2. Different maximum spanning trees give different bases of this same nilpotent space and the same reconstructed integral ring.

This model turns a single missing bit into an overlap-depth dictionary. It still assumes fixed unramified local charts and edge congruences; it is not an absolute shtuka or a height bound.
