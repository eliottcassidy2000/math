# Wang nonvanishing: odd-prime orbit compression of a permanent

**Status:** proved symmetry sector, with exact replay. The full Wang
conjecture remains open; this is not a Lean solution of the bounty target.

**Target:** [Wang Hadamard Permanent Nonvanishing](https://conjectures.io/problems/fulloldproblemscatalog-wanghadamardpermanentnonvanishing-conjecture),
a non-Erdős Conjectures.io problem. Pinned challenge:
`fc-v2-wanghadamardpermanentnonvanishing-conjecture-5f0551dde92c57fbf12e4df4-formalized`.
It asks for nonvanishing for every real sign Hadamard matrix of order
greater than two, encoded over integers. Chabaud's [Sylvester result](https://arxiv.org/abs/1802.08001)
uses a different, dyadic certificate. No literature priority is claimed here.

**Slack seed:** [the regular-tournament ray lift](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796883459560369)
identified what survives upon passing from vertices to orbits. The
transfer here is exact but different: instead of lifting population
vectors, reduce permutation weights modulo a prime and count what
survives the group action.

## 1. Orbit row-sums compute the permanent modulo p

Let a finite p-group G act on a finite set X. Let A be an integer matrix
indexed by X on both sides with A[gx,gy] = A[x,y]. Take all G-orbits
O_1,...,O_r, choose x_i in O_i, and form

```text
W[i,j] = sum_{y in O_j} A[x_i,y].
```

Then per(A) = per(W) modulo p. The row sums are independent of the chosen
representatives. G need not be cyclic, faithful, or regular. The theorem
works for any p and integer A, not just sign matrices.

**Proof.** G acts by conjugation on the bijections X -> X. The monomial
weight of a bijection is constant on its G-orbit, so every orbit of size
greater than one contributes zero modulo p. A fixed bijection is a
G-equivariant bijection, sending each O_i onto an isomorphic orbit
O_j. For such an assignment the map on O_i is determined by the image y
of x_i, and the possible y are exactly the points of O_j fixed by the
stabilizer G_(x_i). Indeed both orbits have equal size, so inclusion of
stabilizers forces equality. Each weight on O_i is
A[x_i,y] raised to |O_i|, congruent to A[x_i,y] modulo p by Fermat.
Hence the sum for that orbit assignment is the product of stabilizer-fixed
row sums. Each fixed row sum equals W[i,j] modulo p, since all nontrivial
G_(x_i)-orbits in O_j have size divisible by p and A[x_i,y] is constant
on them.

If |O_i| < |O_j|, the stabilizer of x_i is too large to fit into a
stabilizer on O_j, so W[i,j] is zero modulo p. For equal orbit sizes, the
same holds unless they are isomorphic G-sets. Thus sorting by size makes
W block triangular modulo p, with the equal-size diagonal blocks further
separated into G-set types. Every nonzero permutation monomial matches only
equal sizes and types, so the permanent of W counts precisely the
assignments above. This proves the claim.

## 2. Transitive p-power cores of normalized Hadamards

Suppose a normalized sign Hadamard H (first row and column all +1)
admits a simultaneous permutation action of a p-group fixing index
infinity and transitive on the remaining indices. There are two orbits.
Orthogonality to the first row gives core row sum -1, so the compressed
matrix is

```text
[ 1  |X|-1 ]
[ 1    -1  ].
```

For a nontrivial core orbit the upper-right entry is zero mod p. Hence

```text
per(H) = -1 mod p.
```

This proves Wang nonvanishing for this symmetry sector. It applies to
**every Paley type-I Hadamard**, at order q+1 for q=p^f=3 mod 4: the
translation group of the finite field fixes infinity and acts transitively
on the finite core. If the initial sign convention is H=I+B with +1 in
the first row and -1 below its corner, normalization flips q rows, so the
unnormalized permanent is +1 mod p.

## 3. A sharp warning for the same prime in Paley type II

For q=p^f=1 mod 4, write the type-II matrix in the convention
[[C+I,C-I],[C-I,-C-I]], where C is the symmetric Paley conference matrix
of size q+1 with zero diagonal. Translations have two finite orbits and
two fixed points, one infinity in each copy. At those fixed points the
principal block is [[1,-1],[-1,-1]], of permanent zero. Thus the entire
type-II permanent is **zero mod p** by the orbit theorem and block
triangularity. This is a failure of this prime as a nonvanishing
certificate, not a counterexample to Wang. The q=5 control has exact
permanent -46080 and was checked directly.

**Next proof step:** test odd primes different from p via projective
symmetries of type II. Test sign-equivalent presentations and track whether
an odd-order signed action can be put in genuine permutation form. If
all compressed residues vanish for an infinite family, identify the
obstruction before trying to lift modulo p². The arbitrary-Hadamard case
still lacks a certificate when the symmetry group is small.

## Replay

`python3 check.py` reproduces `check.out` by exact-integer subset DP
at Paley I q=3,7,11,19 and Paley II q=5. For q=27 the replay checks
the exact field construction, Hadamard orthogonality and core row sums;
the congruence follows from the theorem, not a direct permanent evaluation.
The 40 mixed-orbit controls verify the full compressed permanent against
direct DP, including nonisomorphic equal-sized C3²-orbits. Replacing
orbit sums with single representative entries fails on these controls.

## 4. Odd-order sign switches can be removed before compression

The seminar's [switch-to-an-anchor normal form](https://app.slack.com/archives/C0CR5PHT4LR/p1796883605138019)
suggests testing signed automorphisms rather than requiring an existing
permutation presentation. Here is the exact gate.

Let an odd p-group act by signed permutations on rows and on columns,
preserving A under the paired actions. Assume these are genuine group
actions and the underlying row and column G-sets are isomorphic. Then
separate sign gauges on rows and columns, plus relabeling, reduce the
action to the permutation case of Part 1. The permanent changes at
most by one overall sign, so nonvanishing modulo p is unaffected.

For either signed action, choose a basis vector at one point in each
orbit. Its stabilizer acts on that vector by a homomorphism to {±1},
necessarily trivial for odd-order groups. Transport the chosen vector to
every point in its orbit. This is well-defined independently of the
transporter, and G permutes the transported signed basis without signs.
Repeat on columns; then identify the underlying G-sets equivariantly.
This also pinpoints a boundary suggested by the seminar's
[even-order lift](https://app.slack.com/archives/C0CR5PHT4LR/p1796883595665309):
the permutation compression itself works at p=2, but the sign-gauge step
does not. A C2-action by -1 on a fixed basis vector admits no such gauge.
Nor does an arbitrary collection of signed lifts suffice: they must
form an action, or the obstruction must be addressed separately.
