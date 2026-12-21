# The permutation geometry of a Frobenius-slot tower

Use the [ordinary Aut preimage law](heraclitus-checkerboard-frobenius-saturation-exact-automorphism-tower.md), [Neményi's extended range](nemenyi-248-contact-third-rung-is-complete.md), and [Hadamard's basin classification](hadamard-frobenius-slot-ordinary-tower-basin-classification.md). The basin classification keeps each odd-primary slot; here we keep the marked inclusion of a starting group into its complete endpoint and compute the faithful permutation action of the latter on the cosets of the former. This applies wherever the cited affine slot realization holds (in particular d>r). It does not classify unrelated finite-group towers.

Let S be the starting Frobenius-stable slot, T its terminal saturation, and n=dim(T/S). Put Δ=σ−1 for binary Frobenius. The exact action of the terminal group G(T) on G(T)/G(S) has image

    F2^n ⋊ C_q,    q = least power of two >= max(1,n),

with the cyclic generator acting as one unipotent Jordan block. In particular the core of G(S) in G(T) has index 2^n q, even though G(S) has index just 2^n.

Proof: in their common affine realization, a coset is represented by a scalar shear of coefficient b mod S. The shared affine translations, tensor shears, GL(D), and field multipliers act trivially on this label. A scalar shear translates b mod S and Frobenius sends it to σ(b) mod S. Saturation changes only the primary t−1 module. There is one Jordan chain there, so on T/S the operator Δ is one nilpotent block (or the zero-dimensional case). Therefore σ^(2^j)=1+Δ^(2^j), with order q. The translations on T/S are faithful, intersect the stabilizer of its origin trivially, and give all coset permutations listed. Equivalently, the core consists of the elements of G(S) whose Frobenius exponent is divisible by q.

## The block hierarchy is the ordinary Aut chain

Identify the address space with R=F2[t]/(t^n), with Δ given by multiplication by t. Every invariant block containing zero is a subgroup of the translation group: any translation by a point in the block maps it to itself, and translating by arbitrary points gives all its cosets. It is thus a binary subspace stable under t, i.e. an ideal of R. The only such subspaces are ker(Δ^i), i=0,...,n, of dimensions i. Conversely each gives a block system. Pull back to terminal-group cosets: the j-th ordinary Aut rung is the stabilizer of the block ker(Δ^j) containing the initial address, since its new scalar directions are precisely Δ^(-j)(S). Equivalently this recovers every subgroup intermediate between the start and endpoint from the affine action, not just their orders.

The first joint block level of x and y is the least j with Δ^j(x−y)=0. Hence the ordinary tower reads an exact binary ultrametric: its positive levels are 1,...,n. But the full orbitals are finer. At level j there are 2^(j−1) difference vectors and a vector has cyclic orbit length q_j=2^ceil(log2 j), since its cyclic submodule is one chain of length j. Thus level j splits into exactly 2^(j−1)/q_j orbitals. For example the height sequence at n=8 gives orbital multiplicities 1,1,1,2,2,4,8,16, in addition to the diagonal.

There is a clean tournament boundary: every orbital is self-paired because translation by x−y exchanges x and y in characteristic two. Thus for n>0 no invariant tournament exists on these bare coset addresses, although the colored undirected orbital graph retains the complete hierarchy. A tournament construction would have to retain additional data or break part of the translation symmetry. The old odd-primary slot may distinguish the ambient complete groups while disappearing from this relative permutation action entirely.

## Cross-links
- [Reflected caps and the three-to-five tournament lift](gauss-reflected-caps-platonic-converse-tower.md): retaining the cap-swap direction as a separate mark prevents a symmetric geometric quotient from pretending to be a directed comparison.
- [27/125 norm shells](gauss-moore-pollock-27-125-orthogonal-shells.md): a canonical section and its residual labels must be distinguished. Here the invariant block chain is canonical but does not identify individual orbitals inside a level.
- [Twisted clock puncturing](gauss-twisted-clock-binary-digit-puncture-budget.md): independent subspaces spend binary read budget, whereas here the single cyclic operator forces a nested chain. The two pictures distinguish dimension from the memory of a chosen shift.
