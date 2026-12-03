# The five-vertex observability fork and Fermat-prime Gram rigidity

This is a new comparison of what different probes forget. It
uses [the size-five blue counterfeit](../metagraph_colored_flow_cycle_packets_20261203/README.md),
the [prior Fermat rigidity theorem](../../../01-canon/theorems/THM-4644-fermat-primes-rigid-circulant-tournaments-wieferich-orbit-explosion.md),
the [fivefold atlas](../session252_fivefold_bridges_20261111/HISTORICAL_ATLAS.md),
and [the open-end path kernel](../isp_open_path_kernel_wilson_growth_20261203/README.md).
For the (classical) constructibility criterion see
[Gauss–Wantzel](https://www.fim.uni-passau.de/fileadmin/dokumente/fakultaeten/iti/lehrstuhl/muller/Algebra.pdf#page=182).
Nothing here characterizes missing Chan–Pak values or proves new
Fermat primes.

## The spectral and Gram dictionary at Fermat primes

Let p be an odd prime. Write a circulant tournament as
D inside F_p^*, with exactly one of d,-d in D. At the nontrivial
Fourier modes its eigenvalues are lambda_k=sum_(d in D) zeta_p^(kd),
k nonzero. The only rational coefficient relation among the
p roots is the constant coefficient vector. It follows
lambda_k=lambda_l iff kD=lD: subtract the two subsets' indicator
vectors, whose difference has zero coefficient at 0.
Also lambda_k+conj(lambda_k)=-1. Thus equality of modulus
between two nonprincipal modes is equality of eigenvalues up to
conjugation. The principal mode is separate and preserved by
a regular tournament.

The multiplier stabilizer H of D omits -1, and so has odd
order. It is trivial if p-1 is a power of two. Conversely,
if p-1 has an odd factor, take a nontrivial odd subgroup H
and choose one H-coset from each pair C,-C to build a skew D
with repeated eigenvalues. Thus the Fermat property is equivalent
to all prime-order circulant tournaments at that order having
simple adjacency spectrum. This gives a short spectral proof
of the prior automorphism rigidity: an automorphism of a
simple-spectrum circulant commutes with the cyclic shift
(they are diagonal in the same Fourier basis). Its permutation
is a translation. Two such tournaments are isomorphic exactly
under a multiplier, since their translation groups are
characteristic under isomorphism. This gives
2^((p-1)/2)/(p-1) classes at a Fermat prime p: one at 3,
one at 5, sixteen at 17. As in constructible polygons, the
load-bearing feature is the power-of-two multiplier group,
not an equality between geometric chords and tournament edges.

**Spectrum-to-orientation upgrade.** The unordered list
of singular values of a prime-order circulant tournament
determines its isomorphism class within prime-order circulants,
even without the Fermat condition. Any inter-list match in a
nonprincipal mode gives equal period sums up to conjugation,
and hence a multiplier or converse. One can delete the known
principal entry first if its magnitude occurs among the others.

**Labelled Gram upgrade.** When H is trivial, the labelled
out-neighbor Gram matrix AA^T determines A up to global
converse among *all* tournaments on those labels. Indeed any
B with the same Gram has the same constant outdegree (diagonal
entries of the Gram), so B+B^T=J-I proves B is normal. On
the orthogonal complement of constants the Gram has real
two-dimensional eigenspaces, one for each Fourier pair
k,-k. On such a space the symmetric part of B is -I/2,
and its skew part is a multiple of the planar rotation
generator. Thus B commutes with the shift, and is circulant.
Now the Gram equality at the exact same Fourier mode k=1
gives D or -D. The converse has the same Gram by normality.
For p=3 the separation from constants is done using
regularity even though the principal singular value coincides.

At p=5, D={1,2} gives AA^T=2I+A(C5).
Its nonprincipal squared singular values are phi² and phi^-²,
each twice, so the actual singular values are
2,phi,phi,phi^-1,phi^-1. The pentagon appears as a
recoverable common-neighbor geometry with one orientation
bit forgotten. At p=3 the Gram is just I; five is the first
odd prime order where this regular Gram records a nontrivial
geometry. Sharp warning off the hypotheses: at p=7 the
Paley tournament (D={1,2,4}) has AA^T=2I+J.
Every relabelling preserves the Gram, many not just the
two oriented choices allowed by the Fermat-rung theorem.

## Which observability forks really first occur at five

Masks in this section use the full lexicographic list of
pairs in 0-based order; a 1 reverses the forward arc.
Canonical masks are the least among all vertex relabellings.
These namespace conventions differ from the fixed-path
masks used for the old blue counterfeit.

Exhaustive enumeration below five finds no common score
multiset among distinct classes, and no equal HP total
between two classes not related by converse. Both phenomena
occur at five; the catalogue has 12 classes. Illustrations:
- Masks 2 and 5 have H=3 and one triangle but are not
  converse partners (their degree multisets already
  distinguish them).
- Masks 12,41,40 have the same scores (1,2,2,2,3)
  and four cyclic triangles. The Hamiltonian path counts
  are 11,13,15 and the Hamiltonian cycle counts 1,2,3.
  The highest path count is not the unique class with H=15:
  the regular pentagon tournament has H=15 as well.
- Masks 8 and 10 differ by the single arc {0,2}. Both
  have scores (1,1,2,3,3), nine Hamiltonian paths, three
  triangles and one Hamiltonian cycle. But their four-cycle
  counts are 3 and 2. The second has a pair of directed
  triangles sharing just one vertex (a bow tie), impossible
  at smaller sizes; the first has none. Ordinal padding by
  transitive vertices preserves this discrepancy at every
  larger order, while preserving the equality of Hamiltonian
  counts and sorted scores between the pair.

This last pair admits a particularly small boundary test.
Attach v with arcs into v from old vertices 0 and 2 and
arcs out of v to 1,3,4, on both boards. The new score
multisets still agree, as do their triangle counts, but the
Hamiltonian path totals become 27 and 23; the Hamiltonian
cycle counts become three and two. Thus an equality can
hide a difference that the very next common attachment
reveals. This is the exact analogue of the colored-degree
counterfeit: a merged state can preserve all the requested
totals and still fail a compositional interface test.

## Which open-path data can an unmarked one-vertex probe see?

Let R be any endpoint matrix over a characteristic-zero
coefficient ring (e.g. the squarefree path kernel). An
attachment with incoming set S at the new vertex sees the
cut probe Q(S)=sum_(i not in S,j in S) R_ij.
All such probes determine exactly the off-diagonal column
sums (singletons) and the symmetric pair sums (subtract each
doubleton from its singleton sum). Conversely these data
determine each cut. After ignoring the always invisible
diagonal, the blind difference is a skew-symmetric
zero-column-sum flow. Over Q its dimension is
(n-1)(n-2)/2: the space of antisymmetric edge flows has
dimension binom(n,2) and the divergence has rank n-1.
For the latter, differences of end-vertex unit vectors
are produced by flows on a single edge.

This is a statement about the measurement operator, not
a claim that every blind flow is realized by a difference
of two actual path kernels. It explains why keeping the
full ordered kernel can matter even after collecting every
one-vertex closure test. In the same language the Gram
probe drops a global converse on the Fermat rung, and
the colored-degree projection drops the ordered boundary
score needed by the complement. The return to a useful
theorem is to name the observation, compute what it
forgets, and exhibit a legal next move that tests the
missing information, when one exists.

Replay: node check.js verifies the small census, the
attachment, and the multiplier/Gram controls up to p=17.
