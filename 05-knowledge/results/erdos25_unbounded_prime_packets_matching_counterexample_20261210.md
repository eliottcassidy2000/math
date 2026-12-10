# Unbounded packet covers fail even for genuine prime-divisibility cylinders

**PROVED**, as a limitation of the mixed-tail certificate. There is a
countable collection of **distinct squarefree moduli**, with consistently marked roots of X(X−1), such that Haar-almost every profinite integer
satisfies only finitely many rules, but every tail needs mixed
subpacket cover cost at least 1. Packet size is unbounded.
The two roots each occur on exactly half of every packet, and no
finite list of rational anchors makes most coordinates ordinary.
Thus the obstruction is genuinely mixed, not confined to multiples.
No failure of activated logarithmic density is claimed. The all-zero
specialization is the prime-pool matching model independently found
in the seminar; the new point here is the mixed assignment and
its finite-anchor obstruction.

A packet P is a finite set of primes; each prime carries a mark r in {0,1}, and its event is n=r mod p
for all marked primes in P. A subpacket B⊆P covers it at cost product_(p in B)1/p.
A cover must contain a subpacket of every packet in the family.

## 1. Fake an adjustable Bernoulli edge with real primes

For each n=2^j, j>=4, take a bipartite n-by-n array. To each cell
assign a finite private bank S of primes, disjoint across all cells
and blocks. Take every prime in that bank larger than n, and add
unused primes until the probability that a Haar integer matches at least one marked prime in the bank
first reaches 4/n.
Use residue 0 for cells in the first n/2 left rows and residue 1
for cells in the last n/2 left rows. This is possible by divergence of
prime reciprocals and independence. The final prime adds at most
1/n, so the cell activation probability lies in [4/n,5/n].
Also
```text
λ_S = sum_(p in S) 1/p ≥ 4/n
```
by the union bound. Only finitely many primes have been used at
each finite step, so all banks can be chosen recursively.

A packet on this block chooses a perfect matching of cells, and
chooses exactly one prime from each of its n banks. Its modulus is
the product of those n primes. Distinct choices give distinct
moduli: a prime determines its bank, so its cell and block can
be recovered. By disjointness of the banks, the cells are
independent Haar events. Some packet is satisfied iff the active
cell graph has a perfect matching. In particular it has no
isolated left vertex. Each left row is isolated with probability
at least (1−5/n)^n, bounded below by a fixed positive constant
for n>=16, and the rows are independent. Thus the probability
of any realized packet in the block is at most exp(−c n).
The sum over n=2^j is finite. By the first Borel–Cantelli lemma
only finitely many blocks are realized almost surely, so only
finitely many packets are realized (each block is finite).

## 2. A random formal packet witnesses cost at least one

Choose a uniformly random perfect matching on a fixed block,
then in each selected cell S choose p with probability
(1/p)/λ_S, independently conditional on the matching.
If a candidate subpacket B of size s cannot lie in a formal packet
(e.g. two primes from one cell, or cells sharing a row), its
inclusion probability is zero. Otherwise its specified
partial matching is present with probability 1/(n)_s,
where (n)_s=n(n−1)...(n−s+1). Thus
```text
Pr(B contained in formal packet)
  ≤ (1/(n)_s)(n/4)^s product_(p in B) 1/p
  ≤ (e/4)^s product_(p in B) 1/p
  ≤ cost(B).
```
Here e is the base of the natural logarithm. The middle inequality
uses (n)_s≥(n!)^(s/n)≥(n/e)^s: the average log of the largest s
integers is at least the average over all n, and the second bound
follows by integrating log. The empty subpacket has cost one as
usual, so does not avoid the lower bound.

Any cover contains some chosen subpacket for every formal packet,
so the union bound forces the sum of cover costs to be at least 1.
Deleting any finite collection of rules leaves a whole untouched
block. Restrict any cover of the remainder to subpackets of that
block, and the same bound applies. This also works for deleting
all rules below an arbitrary finite modulus cutoff.

The replacement of adjustable occupations by private prime banks
preserves the matching obstruction for **events** and also
preserves the cover lower bound through probability-proportional
representative sampling. Merely replacing each adjustable edge by
one prime with approximately the right reciprocal would not supply
enough distinct primes at that size. In fact, if cover elements must be nonempty, each one is usable for
at most one block, so every tail has **infinite** cover cost.
The bound of one allows the empty subpacket convention.

## 3. No finite anchor repairs the mixed example

Every formal packet uses exactly one cell in each left row, so
exactly n/2 primes require residue 0 and n/2 require residue 1.
For an affine anchor an+b with a>0, the mark-0 rule is ordinary
at a prime only if p|b; mark 1 is ordinary only if p|(a+b).
These two integers cannot both be zero. All primes in a sufficiently
late block exceed every prime dividing the nonzero integers b and
a+b, even for any fixed finite list of anchors. Thus in every such
packet at least half of the coordinates are exceptional regardless
of the chosen anchor. The proof does not assert any failure of
activated logarithmic approximation.
