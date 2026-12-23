# Exact six-point cyclic triple Gram obstruction: a two-square domino (pass 147)

Directory 000086: operational technology excluded. Independent completion of six-point region following [five-point classification](https://github.com/eliottcassidy2000/math/commit/57d963536b6c102df51102d3155884296faf035c). On the full k=3 Golomb subset orbit bank (n>=6), smallest six-point Gram failure occurs at t>1/sqrt2. For 0<t<=1/sqrt2 every <=6 point principal block PSD. At equality the unique realizable six-graph type having singular determinant is the domino, two squares sharing one edge. Therefore throughout (1/sqrt2, tau] with tau the five-point threshold, the smallest negative principal block has exactly six points.

Witness ordered triples:
{0,3,4}, {1,3,5}, {1,2,5}, {0,2,4}, {0,1,2}, {0,1,3}.
Overlap-adjacency edges 03,05,12,15,24,34,45. Reduced determinant after dividing (1−t)^5 is

    (1−2t²)(1+5t+10t²+10t³+4t⁴).

Second factor positive, so determinant negative at every t>1/sqrt2.

## Finite exact certificate (no floating-point root ordering)
Use pair-bit graph code sum 2^j over edges, j lexicographically enumerates ordered pairs i<j. Canonical representative = minimum code after permutations bringing degrees into nondecreasing order (ties permuted arbitrarily). Generate graph types by adding one vertex with any adjacency subset to every previous type, canonicalize and dedup. Counts for sizes1..6: 1,2,4,11,34,156.

For each six-graph compute reduced determinant C(t) by permutation expansion and exact division by (1−t)^5, same as pass146. Test positivity on [0,1/sqrt2) by expanding

    Q(z)=(1+z)^deg(C) C(z/(sqrt2*(1+z))).

Every coefficient is rational in sqrt2. Multiplication by 2^ceil(deg(C)/2) expresses it as integer A+B sqrt2; signs compared exactly (if opposite, compare squares A² vs 2B²). All but 11 graph types have all nonnegative coefficients (constant positive), hence strict positivity on [0,1/sqrt2). The 11 exceptions and exact normalized-set-backtracking result node counts (no realizations):
```
4060 15
15768 15
15480 15
20444 24
16280 24
15748 15
12248 24
15760 15
28636 36
16344 36
15744 15
```
Backtracking is exactly the triple extension of pass146 with adjacency checks against every prior vertex; choose next graph vertex maximizing 10 times edges to assigned vertices plus its degree (tie smallest label), first triple {0,1,2}. Each feasible prefix uses consecutive ground labels, new labels appended canonically; reject identical triples and reject overlap>=2 iff disagreement with prescribed adjacency. Node counts exclude initial triple, include appended triple. Thus the 11 impossible graphs cannot supply actual orbit counterexamples. The transformed coefficients vanish at endpoint only on canonical codes 15256,21812,32377; first and last also infeasible (36 and33 accepted prefix nodes), middle is displayed domino. Since every five-point block strictly positive through 1/sqrt2, six-point PSD equivalence to nonnegative determinant is rigorous.

For replay, generate C and Q as above; integer transformed coefficient A+sqrt2 B at z-degree j uses sum_{i<=j} C_i*binom(deg(C)-i,j-i)*2^(ceil(deg(C)/2)-ceil(i/2)), adding to A for even i, B for odd i. This checks all 156 graph types without numerical eigenvectors. Positive coefficient test leaves only the listed impossible cases.

## Atlas roots
- [Frozen outside-binomial reversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-frozen-outside-read-permanent-binomial-reversal.md): a core minor can change sign when actual outer choices align.
- [Sparse repair center packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-repair-sparse-centers-linear-packing.md): genuine intersecting witness sets restrict abstract graph realizations.
- [Cyclic connected chords](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-boundary-cover-chord-intersection-steiner.md): shared seam is not independent components.

Gauss's smallest six-point matrix rank Gram failure uses two norm-circle shores; here K3,3 and its near neighbors are specifically impossible. The two squares sharing a seam give the actual six-point wall. This is a local exact comparison-kernel result; seven/eight-point boundary remains next.
