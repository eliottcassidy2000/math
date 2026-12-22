# Project 03 minimum-prime compiler: the next two field ranks read neighborhoods and binary lines
2026-12-22. Restricted multiquadratic Legendre model.

Extends [our maximum-rank twin-blowup compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md) and Hardy's sharp minimum-prime variant. The new counts distinguish named completions even when their top field counts and Parmenides's characteristic vector agree.

## 1. Exact branch defect
Let G=B^(-1)=[[C,U],[U^T,I_k]], C the simple t-vertex target conflict graph, k=nullity C, U chosen so G invertible. Let h=t+k; every module has two named primes, with quotient B and clique flags from B diagonal. All named inertia rows are nonzero. In a rigid set R the module sums S_R=0, B_FF S_F=0, F=R complement. The map to y_R=(BS)_R is an isomorphism from this quotient solution space to ker G[R,R]: indeed y_F=0, S=Gy and S_R=0. Every free module has one independent coordinate x_i. The two prime rows of a free module are x_i and x_i+(G[i,R]y_R); the two rows of a rigid module are both y_i. Consequently branch solution-column dimension is
 d_R=|F|+nullity G[R,R]=h-rank G[R,R].
It has full support iff every coordinate functional on ker G[R,R] is nonzero (free rows have their own x_i). The maximum field in that branch is the full solution space, unique if viable. Lower-degree fields correspond to subspaces of this solution space on which every named row functional is nonzero. Different viable R cannot duplicate any field because the rigid set is determined intrinsically by its actual local XORs. This gives a direct binary matroid avoidance count for all ranks.

The rank-zero branches are exactly independent sets R of C (a helper cannot enter because its diagonal is one). A rank-one nonzero symmetric principal block is vv^T. Its nonzero coordinates must be loops, all in the helper block I_k, so v has support at most one. That sole coordinate is zero on the kernel, so no rank-one branch is viable. Thus at most rank h-1 there is a genuine gap between the top branch and any new branch.

## 2. Next two ranks, exact formulas
For R independent in C, y_R independent. Let b_R count outside vertices i of the COMPLETE h-vertex inverse register G for which G[i,R] !=0; a_R count those with exactly one 1 in that row restriction. Both include helper vertices. The distinct nonzero row functionals are
 m_R=|R|+2|F|-#{i in F:G[i,R]=0}=h+b_R.
All distinct x_i live in independent coordinate directions, so the only duplicates are the free pair when its difference is zero, or the two rigid rows. A hyperplane of the h-dimensional solution space is specified by a unique nonzero normal. It fails full support iff its normal is one of these m_R marks. Therefore
 N_(h-1)=sum_{R independent in C} (2^h-1-h-b_R).
These are actual number fields of degree 2^(h-1), with one fixed corresponding discriminant.

For codimension two subspaces, view their annihilator as a 2D subspace in F_2^h*. It has exactly three nonzero points. Exclude each of the m_R marked points: there are 2^(h-1)-1 planes through a point and exactly one through a pair. No intersection of four exclusion events exists. Triples of marked points on one binary line are exactly {x_i,x_i+G[i,R]y_R,y_j}, with G[i,R]=e_j. This is because a relation among three marks must cancel every independent x_i, and the rigid coordinates have no relation. There are exactly a_R such triples. Thus the contribution from each rank-zero branch is
 T_R=[h choose 2]_2 - m_R(2^(h-1)-1) + binom(m_R,2) - a_R,
 where [h choose 2]_2=(2^h-1)(2^h-2)/6.
Rank-one branches impossible. Rank-two branches, if full-support, contribute exactly one field apiece. Therefore
 N_(h-2)=sum_{R independent in C} T_R + J_2
for h>=3, J_2 the number of R with rank G[R,R]=2 and all coordinate functionals nonzero in its kernel.

J_2 itself has a purely graphical characterization:
- No helpers: C[R,R] must be a rank-two alternating form. Its nonzero row labels in a hyperbolic binary plane yield a complete bipartite or complete tripartite graph, with optional isolated vertices (zero row label). In the bipartite case each nonzero part must have at least two vertices; in the tripartite case all three parts nonempty suffice. Proof: factor the rank-two form by labels in F_2²; the three nonzero points pair nontrivially exactly when distinct. Full support means no column label is a coloop in this label matrix, i.e. removing any one label preserves rank two. The stated part-size tests are exactly that.
- At least one helper: the rank-two form is nonalternating and isometric to diag(1,1). The two norm-one labels occur only at helpers, with no pair of helpers having nonzero off-diagonal (I_k). Thus at most two helpers, one of each orthogonal label. One helper is a coloop because all target nonzero labels have norm zero and hence only one possible label. Two helpers require at least one target with nonzero isotropic label (pairing 1 with both), and every other selected target either that label or zero. Equivalently the selected target set is independent, both chosen helpers have identical nonempty neighbor subsets in it, and no selected target is adjacent to just one helper. These exact tests avoid a rank search.
This gives a full two-step hierarchy: independent sets, then neighborhood size, then neighborhood singleton/actual binary-line structure and rank-two permitted conflicts.

## 3. Same characteristic vector, different arithmetic count
For edgeless C on t vertices, k=t, h=2t and U invertible. Every target subset is independent. If the column weights of U are w_j, then sum_R b_R = sum_j(2^t - 2^(t-w_j)), so
 N_(h-1)=2^t(2^(2t)-1-3t)+sum_j 2^(t-w_j).
At t=3 choose U with columns 001,011,101 versus 011,101,111, in both cases every column has its first binary bit one. Both are invertible and characteristic vector of the marked old radical is e_1 (U^T e_1=ones), so both belong to the same Parmenides marked bilinear completion class. Yet their counts in descending ranks 6,5,4 are respectively (8,440,3446) and (8,437,3378). The rank-two branch counts are 5 and 7. Thus the arithmetic rank census detects the named partner basis, not just the pair form up to a completion isometry, and not merely the top intersection lattice.

## 4. Verification
216 sampled invertible minimum-prime registers drawn from every simple target graph through t=4 with 3<=h<=6; independently inverted G, built the actual 2h-vertex blown-up adjacency, iterated *every* binary diagonal E, and computed ker(A+diag E) directly. The coordinate functionals are the cosets of the unit coordinate vectors modulo its row space. For each branch with dimension at least h-2 and all functionals nonzero, directly enumerated all annihilator subspaces through codimension two, using distinct nonzero cosets; a two-dimensional space counted three times by its unordered basis pairs. The predicted three counts matched all cases. The two explicit t=3 witnesses were independently replayed. This tests the arithmetic-field rank formula without assuming the quotient branch identification in the direct computation.

## Three reopened archive routes
- [LRC depth independence polynomial and Vitali wall](https://github.com/eliottcassidy2000/math/commit/798f728b61a1c0b08c74fa35a2ae1b0878316ee5) retains the overlap beyond the zeroth-order independence count: our next rank weights each independent set by its union of neighbor ports.
- [March Paley P7 Fano design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b) retains the actual 3-point binary line; codimension two uses precisely lines among marked normal vectors, not all 3-subsets.
- [June LRC canonical-tuple domination and CRT correction](https://github.com/eliottcassidy2000/math/commit/f654847bad0718ea84c0d5fc914d6112234d7ad7) separates a true low-dimensional residual certificate from a factorization analogy. Here the identity helper block rules out every rank-one branch exactly, rather than assuming a rank defect can be paid independently.

These are exact finite counts, complementary to Heraclitus's top field intersection metric and Parmenides's characteristic-vector completion classification. No global norm descent, PH separation, or numbered Erdős conjecture claimed.
