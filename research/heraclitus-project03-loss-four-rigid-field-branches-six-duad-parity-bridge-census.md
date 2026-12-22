# Loss four in the 5t-prime compiler is a six-letter duad geometry

2026-12-22. Extends Fermat's new rank-defect result for the [Erdős 5t-prime compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md). The precise new result classifies and counts the NEW maximal branches of deficit four, not all codimension-four subfields inherited from top branches. It is compatible with [Shannon's general singular inverse-form formula](https://github.com/eliottcassidy2000/math/blob/c61df3b6bc6cfaf0f9c54c3d5a9bb53644ee38a6/research/shannon-project03-singular-inverse-form-near-maximal-neighborhood-fields.md).

## 1. Identify the actual fourth-loss branches

For the original t doubletons and t tripletons, B=[[0,I],[I,C]] where C is symmetric zero-diagonal target adjacency. Write scalar module sums (a,b) and y=(b,a+Cb). If R marks rigid doubletons, T rigid tripletons, then b is supported R; rigid tripletons force T⊆R. Their scalar equations give a=Cb+diag(1_T)b, and a_R=0, hence M b_R=0 for M=C[R,R]+diag(1_T). The rigid functionals must all be nonzero on the kernel (full coordinate support), and the free modules have independent internal perturbations. The branch is thus viable iff ker M has full support, with maximal rank 3t−2|T|−rank M. This verifies the peer formula directly.

If |T|=1, the quadratic identity b_R^T M b_R=0 makes that coordinate vanish; if |T|≥2 its diagonal is not zero so the rank loss is ≥5. Hence every new maximal branch at loss four is exactly an induced subset R whose adjacency has rank four over F2 and whose kernel has full coordinate support (T empty). Compare peer's loss-two bipartite and tripartite classes. The rank-four layer has a new six-label description.

## 2. Fifteen types on six labels; the parity bridge criterion

Let A be the adjacency of the induced graph on R. Alternating rank four means there are named vectors v_j spanning a nondegenerate symplectic 4-space with A_ij=<v_i,v_j> (take the quotient of F2^|R| by ker A under its alternating pairing). The quotient
    V = {x∈F2^6: Σ_i x_i=0}/<111111>
with dot pairing is such a space. Its 15 nonzero vectors are represented uniquely by two-element subsets of the six labels (a four-set is complementary to one). Thus every nonzero v_j is a duad; v_j=0 is an isolated graph vertex. Equal duads are mutually nonadjacent; distinct duads are adjacent exactly if they share one endpoint. This realizes the whole rank-four graph as a repeated-duad blowup of L(K6), plus isolated vertices. Conversely every spanning assignment of those types gives rank four.

Let H be the multigraph on six labels whose edges are the nonzero named duads, preserving repetitions. Let c be its number of components including isolated labels. The duad incidence span in F2^6 is the even-sum space on each component, of dimension 6−c (a basis is the spanning forest). The all-ones vector belongs to it iff every component has even order. The rank after quotient is therefore 6−c−1[all components even]. Rank four holds precisely in the following two cases:
- connected H;
- H has exactly two components of odd order.

Full support of ker A means no named coordinate is a coloop of the vector family, equivalently removal of ANY one named duad does not decrease the span rank. Deleting a nonbridge or one of several parallel copies cannot decrease it. The remaining test is a literal **parity bridge law**:
- If H is connected, every bridge must split it into odd/odd components. An even/even split loses one rank in the quotient; odd/odd keeps rank four.
- If H has two odd components no bridge is allowed (a split produces three components).
Zero vectors impose no obstruction. This is a complete structural iff criterion. In particular the ordinary graph's false-twin packets can be recovered from one multigraph on only SIX latent labels, of any size. The representation is unique up to permutations of the six labels: every two spanning realizations with the same Gram matrix are related by a unique symplectic isometry; there are 15·8·3·2=720 such maps (symplectic basis choices), and permutation of six labels is faithful on the 15 duads, giving all 720.

## 3. Exact labeled census of all viable rank-four graphs

Use a simple support H_0⊆K6, with any number of repeated selected edges. Its rank is the same as the multigraph rank. Call an edge critical when its single deletion decreases rank (connected even/even bridge or any bridge in the two-odd-component case). If H_0 has m edges and q critical edges, require >=2 copies of each critical type and >=1 of each of the remaining m−q types. Add any number of zero labels. The exact EGF for the number L_n of labeled rank-four full-kernel-support simple graphs on n vertices is
    Σ_(n≥0) L_n z^n/n! =
       e^z/720 Σ_(rank4 supports H_0) (e^z−1−z)^q (e^z−1)^(m−q).
The division is exact: the isometry action on each spanning named assignment is free and transitive among representations of the same adjacency. This is a fixed 15-type sum, with no unbounded graph search. Enumerate all 2^15 supports and compute rank using the duads plus all-ones. There are 31,232 rank-four supports; their counts by (m,q) are:
```
4: q4=840
5: q0=168 q1=840 q2=1680
6: q0=2380 q1=2520
7: q0=5580 q1=840
8: q0=6315 q1=120
9: q0=5005
10: q0=3003
11: q0=1365
12: q0=455
13: q0=105
14: q0=15
15: q0=1
```
First values at n=4..12: 0, 28, 3388, 134708, 3440108, 70733544, 1297362696, 22365667016, 372705118016. Independently enumerated all labeled simple graphs through n=6, testing rank and rank of every single-column deletion; 0,28,3388 matched exactly. At n=5 the full kernel must be the all-ones line, so these 28 graphs are the 12 labeled pentagons, 15 labeled bowtie graphs (two triangles meeting at a vertex), and K5. Each is even degree and rank four; this exhausts the census. That is a literal 3-to-5 cycle/Platonic-graph combination, not a conjectural numerical coincidence. In any original compiler graph C each induced R of this class supplies exactly one new maximal branch of rank 3t−4. The formula does not count codimension-four subfields of lower defect branches; those require separate normal matroid information.

For reproducibility: rank of a duad family v is rank([63,...v])−1 with 6-bit representatives. For each support, count critical edges by repeated deletion. To get the EGF coefficients without floating point, assign n named sites successively to m edge categories, with respective minimum sizes 1 or 2, and leave all unassigned sites in the zero category; the multinomial count is Σ ∏ binom(remaining,j). Multiply counts by the support table and divide by 720.

## Archive routes
- [Petersen planar repair graph as L(K6)](https://github.com/eliottcassidy2000/math/commit/c178c8b2b45bdf0145d1156782e6cd0938cd4167): the same 15-type adjacency arose from disjoint matching factorizations; now duad intersection is the precise symplectic Gram, and the six labels have different meanings.
- [Prime-cycle Jordan law on marked duad torsion](https://github.com/eliottcassidy2000/math/commit/100d2ccb578015b96790f94b27ef2ef690fcbbb4): retain the incidence carrier and remove a named constant direction; here characteristic two uses the even-sum quotient by all-ones, not the mod-odd critical group.
- [Fixed-basis alternating square-zero symplectic quotient](https://github.com/eliottcassidy2000/math/commit/d1308ca4c4ee177820aae4b97f8be7fb4dd09aa4): exact marked form constraints distinguish same-Jordan-type graphs; here full kernel support becomes the parity bridge obstruction after symplectic reduction.

This is a new finite arithmetic branch census, not a proof of global shtuka, Fermat primes or a complexity conjecture.
