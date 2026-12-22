# Binary moment rank as exact cooling geometry: coset leaders, sharp parity-budget, genuine spill packets

2026-12-22. Independent finite Gilbreath work, extending the prior [20-million scan and affine-direction packets](https://github.com/eliottcassidy2000/math/blob/3d56460efab7b2de0b9f9b6047946e91e9196508/research/hadamard-gilbreath-genuine-20million-record-affine-derivative-packets.md) and [Heraclitus's signed quadratic derivative receipts](https://github.com/eliottcassidy2000/math/blob/a661e654c58130b907c7afd1ba07cfd98d26dfe6/research/heraclitus-gilbreath-quadratic-derivative-receipts-genuine-spill-15.md). Instead of assuming a quadratic Boolean truth table, read its literal moments over F2. This is a Reed–Muller coset-leader problem (compare the classical [classification of cosets of R(m−3,m)](https://www.sciencedirect.com/science/article/pii/0012365X94901139)). The derivation and application below are self-contained, no literature-priority claim.

## Exact first/second moment fiber

For f:F2^k→F2, let v(x)=(1,x)^T and M=Σ_x f(x)v(x)v(x)^T over F2. Its diagonal is exactly its first column. This matrix is equivalent to the full parity syndrome of all monomials of degree ≤2. The least possible support size among all completions of this syndrome is:

* 0 if M=0;
* r=rank M if M is nonalternating;
* r+2 if M is nonzero alternating.

Proof of lower bound: write M=VV^T for the columns v(x) of the support, so wt≥rank. If M is alternating and nonzero, every row of V has even weight and the row of ones is in its row space; this row is a nonzero radical vector for the dot product. Thus r+1≤dim row(V)≤wt−1.

For nonalternating M, pass to its nondegenerate quotient and choose an orthonormal basis, possible for nonalternating symmetric forms over F2 (split into unit lines and hyperbolic planes; a unit line plus hyperbolic plane becomes three unit lines). The marked vector e0 represents the characteristic vector, since B(x,x)=B(x,e0). Its coordinate vector in the orthonormal basis is therefore all ones. The resulting V has rank r, first row all ones, and distinct columns. For alternating M of rank r>0, take the even-weight space E in F2^(r+2). The quotient E/<ones> is symplectic dimension r. Choose a symplectic isomorphism from the nondegenerate quotient of M to this quotient, and lift linearly to E, sending e0 to ones (e0 belongs to the radical). This supplies the required V. If any columns were repeated, cancelling two would contradict the lower bound. Both constructions therefore lift to actual subsets of the original named F2^k, not multiset shadows.

The number of minimum-weight completions is also exact. Write S(2a)=|Sp(2a,2)|=2^(a²)∏_{i=1}^a(2^(2i)−1), S(0)=1. For nonalternating rank r it is O(r)/r!, where O(2a+1)=S(2a), O(2a)=2^(2a−1)S(2a−2). All full-rank factors differ by an orthogonal matrix and column permutations act freely. The odd orthogonal formula follows by fixing the characteristic vector and its symplectic complement. In even dimension choose the image of a norm-one vector (2^(r−1) choices); it and its translate by the characteristic vector form an orthonormal pair, leaving a symplectic complement. For nonzero alternating rank r the number is 2^k S(r)/(r+2)!: choose the symplectic isomorphism above and any linear lift (2^k choices after fixing e0). Conversely a minimum factor necessarily spans E; all its choices arise this way. For M=0 the unique minimum is empty.

Exhaustive checks over all 2^(2^k) truth tables for k=0,…,4 match both formulas for every syndrome. There are 2,4,16,128,2048 syndromes. At k=4 the strata (rank,type): 0A:1, 1N:16, 2N:120, 3N:560, 2A:35, 4N:840, 5N:448, 4A:28. The 35 here counts rank-two alternating forms in dimension four, the same Gaussian coefficient [4 choose 2]_2 as the October arithmetic incidence lines, with a specific map: each rank-two alternating form has a two-dimensional radical and is uniquely determined by that radical. This is not just an echo of the integer 35.

## More general moment bound: no source-degree promise

Use vectors v_d(x) containing all squarefree monomials of degree≤d (constant first). Form M_d=Σ f v_d v_d^T, read by the parity moments of degree≤2d. The identical rank/rank+2 lower bound holds even though the feature-vector image may forbid the abstract factorization and hence the bound need not be sharp for all d>1. Any one-sided cooling decision with this bound is valid for ALL completions of the retained moments. Distinguish this from evaluating the weight of a promised quadratic truth table using its Arf phase.

On the four genuine record spills, independently reconstructing the local prime gaps as before, a backward DP chooses disjoint contiguous power-of-two blocks (arbitrary starts). A certified packet pays its full actual support if the moment bound is tight (d=1 or2), or if the previous affine-direction quadratic receipt is tight. Zero slots may be left out. Comparing optimum packet counts in the respective families:

| spill length | actual ones needed | prior affine receipt | mixed moment/affine receipt |
|---:|---:|---:|---:|
|135|59|11|5|
|152|67|13|6|
|163|71|12|6|
|216|107|21|11|

The largest spill has a rank-13 32-slot block at offset2, rank-10 16-slot block at34, 6-one quadratic receipt at50, rank-11 blocks at69 and85, rank-13 and15 blocks at102,135, rank9 blocks at167,183, and rank8 at200, plus an initial 2-one packet. These are finite literal receipts. Most d=2 packets on length16 use all 16 independent moment bits, and on length32 use 31; this is a reduction in the number of structured weight certificates, not necessarily raw parity reads.

## Exact raw binary-query separation

For an arbitrary unrestricted n-slot binary tail, a deterministic adaptive XOR verifier that certifies wt≥h on a positive transcript must use ≥h **independent** queries. Indeed its transcript is one consistent affine linear system of rank t; choose t independent columns spanning the image and set all other coordinates zero, yielding a completion of weight≤t. This argument also works with adaptive choices: any completion that matches the transcript receives exactly the same sequence of questions. Conversely a known witness of h positive positions supplies h singleton queries, so h is the exact best positive transcript budget, not a universal adaptive algorithm. A negative transcript requires ≥n−h+1 independent queries by complementing all bits.

A universal fixed XOR bank deciding the same threshold for every unrestricted input needs rank n. If a nonzero mask z in its kernel has support s, choose an input zero on that support with min(n−s,h−1) ones outside. It is below h but toggling z makes it at least h. Thus a literal distinction between fixed global certification and a selected positive witness arises independent of the packet family. At the 216-slot real record with 107 ones, the positive unrestricted threshold transcript budget is exactly107; a fixed all-input bank costs216. Smaller budgets require genuine arithmetic restrictions on the permitted completions, rather than changing the read basis.

## Three niche historical mechanisms

* [Session197 cyclic Gram forest](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/session197/path-polynomials/CYCLIC_GRAM_FORESTS.md): actual path-cover coordinates and the physical bilinear kernel, rather than all formal compositions. Here actual marked support columns give the Gram factors and rank bounds.
* [June overlap-density moment gap at six vertices](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/05-knowledge/results/overlap-moment-cut-FINDING-2026-06-15.md): continuous PSD misses the c5=10 integrality hole. The extra two in the alternating binary moment fiber is a literal discrete radical obstruction, not a continuous PSD condition.
* [October arithmetic free bits and marked symplectic spread](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/05-knowledge/results/free_bits_signed_incidence_20261028/README.md): joint Liouville parity changes the true query budget, and its 35 dependent triples correspond to the 35 binary two-spaces. Here rank-two alternating syndromes are indexed by their radicals, exactly those two-spaces in F2^4. The two extra support points are forced by the constant coordinate and parity, not by unmarked symplectic rank alone.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/ac64d62486e09bb424aebd7d60b4e8310a1ee372/research/code/hadamard_gilbreath_binary_moment_fiber_rank.js). No uniform leading-wall bound follows yet; it needs an arithmetic constraint on prime adjacency/size, preferably expressed as a relation between these literal moment banks and the next incoming half-gap.
