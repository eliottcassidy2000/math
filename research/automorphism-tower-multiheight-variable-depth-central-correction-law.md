# Variable-depth affine seam: all central correction factors and their actual scalar receipts

Combine [Gauss's no-mixed-carry theorem](https://github.com/eliottcassidy2000/math/blob/12f470fa041be583788a3421617ea141b56583fc/research/gauss-multi-height-central-automorphisms-no-mixed-carry.md) at translation depth 1 with [Euler's variable-depth determinant theorem](https://github.com/eliottcassidy2000/math/blob/ee3ae91bd8f052347ac2f84502351e69b518e01a/research/euler-multiheight-affine-variable-reading-depth.md). Let Q_u=(E[p^u])^r⋊Aut(E), 1≤u≤A, with ascending heights a_i, gaps d_i=a_i−a_(i−1), a_k=A, suffix multiplicities M_i. The center length is L=A−u, and the p-primary abelianization has lengths l_i=d_i−1. We compute all central automorphisms, and their scalar action on the center, simultaneously for every depth.

## 1. General central correction law: still no mixed carries
Put m_i=min(l_i,L). For p odd, identify Z(Q_u)=C_(p^L) by principal-unit generator at depth u, and the ith abelianization coordinate by a principal generator at depth 1. The inclusion i sends the center generator into p^(u−1)M_i times the ith abelianization generator, possibly up to a common unit normalization of generators (one can choose compatible generators so equality is exact).

A hom f:Q_ab→Z is specified by f_i mod p^(m_i), with source generator sent to p^(L−m_i) f_i. Set
```
λ(f) = Σ p^(A−1−m_i) M_i f_i mod p^L.
```
Then the correction q↦q f(q) is invertible iff 1+λ(f) is a unit, and composition is f+g+λ(f)g. This formula retains the actual center action as a scalar.

Whenever k≥2 and i≠j, A−1−m_i−m_j≥k−1≥1, because A=k+Σl_h. Hence every mixed correction vanishes in the j-th coordinate, independently of translation depth! Also A−1−m_i≥1. Every f is therefore invertible, and each coordinate law is the independent cyclic principal-unit law
```
x ⋆_i y = x+y+p^(A−1−m_i)M_i xy mod p^(m_i).
Aut_cent(Q_u) ≅ ∏ C_(p^(m_i)).
```
For k=1, u>1 the same conclusion holds since A−1−m_1=u−1≥1; for k=1,u=1 the known tame-unit exception is determined by M_1 mod p.

Thus even when distinct affine shears have real higher-depth commutators, neither increasing nor decreasing the translation depth introduces any mixed term into the central-automorphism group. This is an exact all-depth typed distinction between the two operations.

## 2. Exact scalar receipts and kernel Smith type
The restriction Aut_cent(Q_u)→Aut(Z(Q_u)) reads the principal scalar 1+λ(f). For each coordinate define
```
r_i=max(0, m_i−u+1−v_p(M_i)),  R=max_i r_i.
```
Its image is exactly C_(p^R); the image from coordinate i is order p^(r_i), by the principal-unit valuation formula (trivial if r_i=0). In particular all central corrections fix the old center pointwise iff every m_i≤u−1+v_p(M_i). This criterion is sharper than just counting how much of the OLD center is visible in its abelianization: the latter sees gap length l_i, whereas the true reverse correction is limited by m_i=min(l_i,L).

The kernel is also computable without enumerating automorphisms. For every t≥0 let
```
K(t)=Σ min(t,m_i) − max_i max(0,r_i−max(0,m_i−t)).
```
Then p^K(t) is the cardinality of the p^t-torsion of the kernel: the first term counts the torsion of the product source, and on each cyclic factor its image has the displayed shrunk exponent. The images nest in a cyclic group, so their combined image is the largest of them. The successive differences K(t)−K(t−1) are the number of positive Smith lengths at least t, giving the full kernel type. In particular its total length is Σm_i−R.

## 3. Sharp static optimization for the next-center exponent bound
At fixed A,k,multiplicities,u and desired old-center visibility D≥0, Euler's condition is d_i≤u+D+v_p(M_i). Requiring additionally that the entire central-automorphism group has exponent at most p^B imposes d_i≤B+1 if B<L (and no new condition if B≥L). These constraints are both necessary and sufficient because of the exact formulas. Starting at all gaps 1 gives the following sharp feasibility rule:
```
if B<L: A ≤ Σ_i min(B+1,u+D+v_p(M_i)),
if B≥L: A ≤ Σ_i (u+D+v_p(M_i)).
```
Every total between k and that capacity is achieved by distributing excess gap length. This optimization prices all central corrections, so upper-bounds the actual next center; it does not claim every correction is invariant under ordinary Aut.

Example p=5, heights (2,4,6), one copy each: at u=1 the three l_i are 1 and the group of central corrections is C₅³, with scalar image C₅ (some corrections act nontrivially on the old C_(5^5) center). At u=2 exactly the same three independent correction slots survive, but the whole center-action receipt becomes trivial, because m_i=1 and u−1=1. Thus erasing the scalar action does not erase the correction directions, a useful distinction for an ordinary-Aut coupler.

The atlas's mixed Heisenberg bracket and Ferrers cut are complementary: paired shears can couple if their precision overlaps, whereas the adjacent gaps here consume a total budget that is too large for any mixed correction. This is an exact finite affine test for a proposed conditional register, not yet the dynamic production of differing u in a tower.
