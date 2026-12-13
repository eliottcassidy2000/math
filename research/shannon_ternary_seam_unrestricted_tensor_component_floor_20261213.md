# An unrestricted ternary seam floor via paired tensor differences

For an arbitrary ternary covector board on N=3^r addresses with r≥4, the fraction of zero pairs is at least **1/90**. In particular an 81-row board has at least **36** zero pairs, without any translation invariance. The [27-fiber construction](https://github.com/eliottcassidy2000/math/tree/7cf0ab636fd1560f596a04ae5ab8e3cee1445fcf/research/ternary_seam_zero_mask_ovoid_optimum_20261213) gives 81 zero pairs on 81 rows. This is an unrestricted lower bound, not an equality claim.

## Add infinity and pass to trace-free tensors

Work first in address dimension four. Lift each of the 81 rows to a singular vector (1,x,z(x),x·z(x)) in the split 10-dimensional space, and add the infinity vector (0,0,0,1). For the polar form B of st−x·z, finite pairs have polar product equal to the seam label and infinity has pairing 1 with every finite point. Let G be the 82-vertex graph of zero pairs. Infinity is isolated.

Replace each lifted vector w with T=w⊗w in Sym² of the 10-dimensional space. The pairing on Sym² satisfies ⟨T_u,T_v⟩=B(u,v)². It is nondegenerate (diagonalize B and use that 2 is a unit). The tensors lie in the 54-dimensional hyperplane perpendicular to the inverse-form tensor, since B(w,w)=0. That inverse-form tensor has norm 10≠0 in F₃, so the hyperplane pairing is nondegenerate. For any independent set of t vertices in G, the tensor Gram matrix is J−I of rank t, or t−1 if t≡1 mod 3. Hence the independence number is at most 55.

## Zero pairs in different components consume isotropic directions

Suppose for contradiction there are M≤35 zero edges. The number k of connected components is at least 82−M≥47 and at most 55 because one representative from each is independent. For each nontrivial component choose one zero edge u,v and take u as its representative. Put W for the tensor span of a nondegenerate subset of the representative Gram matrix: use all k if k≢1 mod 3 and any k−1 otherwise. Its dimension is at least 47, so W⊥ in the 54-space is nondegenerate of dimension at most seven.

Each selected difference T_u−T_v is singular and perpendicular to every representative: its pairings with representatives in other components are 1−1, and those in its own component are 0−0. Two such differences in separate components are mutually perpendicular for the same reason. Their span is therefore totally isotropic in W⊥ and has dimension at most three. Moreover they represent **distinct projective points**. The contraction map of T_u−T_v from the dual to the original vector space has image span(u,v), since those lifts are independent. Proportional differences from different components would force equal images, but then the lifts of both pairs would be in the same totally singular two-space, contrary to nonzero cross pairings. Thus the number c of nontrivial components is at most (3³−1)/2=13.

## Close by deleting the cycle excess

There are v=82−k+c nonisolated vertices. The cycle excess β=M−82+k is the number of edges outside a spanning forest. Delete at most β vertices, one endpoint per such edge, to leave a forest on the remaining nonisolated vertices. It has an independent set of size at least ceil((v−β)/2). Add every original isolated vertex to get
    α(G) ≥ 82−v+ceil((v−β)/2) = 82−floor((M+c)/2) ≥ 58,
contradicting α(G)≤55. Therefore M≥36. No enumeration is used.

For higher ranks restrict covectors to each affine four-flat. Every pair lies in the same number of these flats, so averaging transfers the local lower proportion 36/binom(81,2)=1/90 to the full board. 

The useful distinction from the translation-invariant blocking proof is that each *different component* of a sparse zero graph must supply a new isotropic tensor direction. Ordinary rank counts only how many matrix entries changed and misses this second restriction.
