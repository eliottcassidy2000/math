# Universal interval-cycle unmarking gap, including short marks on long intervals

2026-12-27. This closes the overlap-encoding loophole in the marked k-nacci renewal: no restriction relating physical cycle length to macro-interval length is needed. It strengthens the [arbitrary odd dimer gap](https://github.com/eliottcassidy2000/each-problem/blob/a21b8dd544a0d884773ca831e6807fad852b7974/chan-pak/interval-renewal-arbitrary-odd-dimer-unmarking-gap.md), and is independent of the forbidden Hamilton counts 7 and 21.

## Theorem

Fix k>=2. In a tournament T choose one distinct directed simple odd cycle C_I for every interval I of [1,n] of length 2,...,k, with C_I and C_J vertex-disjoint iff I and J are disjoint. No restriction on the number of vertices of C_I beyond being an odd cycle. Let Z_T(x) be the unrestricted odd-cycle packing polynomial. For every fixed x>0, the marked polynomial R_n(x) is the renewal with monomers of weight 1 and all other tiles of weight x, but there is a strict exponential gap:
```
Z_T(x) >= [(M^4+x E_00)^floor((n-4)/4)]_00   (n>=4),
M_{0,0}=1, M_{0,j}=x (1<=j<k),
M_{j,j-1}=1 (1<=j<k), all other entries zero.
```
Here E_00 has just its (0,0) entry equal to 1. In particular with lambda= spectral radius(M), gamma= spectral radius(M^4+x E_00)^(1/4)>lambda,
Z_T(x)>=c(k,x) gamma^n, uniformly in the chosen support bank and its completion. The ratio to R_n(x) grows exponentially. For k=2,x=2, gamma=((19+sqrt(249))/2)^(1/4)=2.04208617..., whereas lambda=2. Larger lower bounds are available for more restrictive carriers.

## 1. The containment guard

For an interval B=[a,b] with a>=3 and b<=n-2, take U_B to be the union of supports of any collection of marked cycles whose intervals lie in B. If a marked cycle C_J is contained in U_B, then J must be contained in B. Indeed if J contains a site less than a, either J is wholly disjoint from B (immediately impossible) or contains a-1. The marked dimer [a-2,a-1] intersects J but is disjoint from every interval in B. Its physical support is disjoint from U_B, contradicting C_J subset U_B. The right-hand argument uses [b+1,b+2]. If J is disjoint from B, disjointness also implies its nonempty support is disjoint from U_B. This argument applies to any selected subset of the marks within B.

In particular **no marked cycle other than C_I itself can sit inside the support of an interior marked dimer I**. The only interval of length at least two contained in I is I itself. This observation eliminates the possibility of hiding extra triangles as long-interval marks, even if such marks are physically just triangles.

## 2. One new cycle in every interior four-site block

Let B=[a,a+3] lie away from the two-site endpoint guards. Its three dimer marks are C_[a,a+1], C_[a+1,a+2], C_[a+2,a+3].

If any dimer has length >=5, its induced tournament contains a directed triangle: a shortest directed cycle in a tournament is a triangle (a chord otherwise cuts off a shorter cycle). This triangle is distinct from the dimer itself, and by the containment guard cannot be another mark anywhere in the bank. Its support lies wholly in that dimer.

Otherwise all three dimers are triangles. The first and third are disjoint, so their two nonempty intersections with the middle triangle cannot both have size two. A consecutive pair therefore shares exactly one vertex. Its union S has five vertices and is strongly connected, being a union of two directed triangles sharing a vertex. It contains at least one further triangle and at least one directed five-cycle. A direct exhaustive check of the four unspecified cross arcs suffices; see the table below.

Both extra cycles lie in the union of these two dimers, corresponding to a guarded three-site interval B'. By the containment guard the only possible marked interval besides the two dimers inside B' is B' itself (if k>=3). Thus of the extra triangle and extra five-cycle at most one can be a mark. At least one is a wholly new odd cycle. It lies in U_B, independent of any cycle length convention for the longer marks.

To check the five-site assertion, label the known arcs r->u->v->r and r->w->z->r. Vary the arcs (u,w),(u,z),(v,w),(v,z) in low-bit-first order, 1 meaning the written direction. The total number of triangles and five-cycles, respectively, is
```
(3,1) (4,2) (4,1) (4,1)
(4,2) (4,3) (5,2) (4,2)
(4,2) (5,2) (4,1) (4,1)
(4,3) (4,2) (4,2) (3,1).
```
Enumerated each directed simple cycle once, beginning at its smallest vertex. The two prescribed triangles account for just two of the counts. This is a complete 16-case certificate.

## 3. Compose the repairs without losing the old paths

Tile the interior sites starting at 3 by disjoint aligned blocks of length four, leaving the last two sites and a remainder of fewer than four sites unused. Choose one extra unmarked cycle per block as above. The selected extras are pairwise disjoint, because their supports lie in unions of marked intervals wholly within pairwise disjoint blocks. An extra in block B is disjoint from every mark whose interval is disjoint from B.

Now count all compositions using ordinary tiles of lengths 1,...,k and an additional tile of length four usable only at these aligned block starts. An ordinary nonsingleton uses its indicated marked cycle; the extra tile uses the block's chosen unmarked cycle. This is an injection into actual vertex-disjoint cycle packings. Distinct extra tiles are read back from their physical cycles, none is a mark, and ordinary marked cycles recover the other nonsingleton intervals uniquely; all remaining sites are monomers. Weight is preserved, including for marks of arbitrary length. There is no assumption that all unrestricted packings are of this form.

At a site boundary state j is the number of remaining sites in an unfinished ordinary tile. The matrix M above is exactly its one-site transfer. A four-site block allows M^4 plus one alternative from free state 0 to free state 0 of weight x. Starting and ending free and treating the outer/remainder sites as monomers gives the displayed bound.

M is primitive for x>0: directed countdown returns every state to 0, the outgoing transitions reach every state, and 0 has a loop. M^4 is primitive too. Strict Perron monotonicity gives spectral radius(M^4+x E_00)> spectral radius(M^4)=lambda^4. Primitive matrix asymptotics give the uniform lower bound with gamma>lambda. The constant absorbs the four endpoint guard sites and the at most three leftover sites. In contrast R_n=(M^n)_00=Theta(lambda^n). Thus this is an extensive obstruction, not just a single forbidden small rung.

## 4. Relation to the Hamilton count and the archive

At x=2, the ordinary Hamilton count equals Z_T(2), by the odd-cycle packing formula (also contained in [Lass, Variations sur le thème E+Ê=XY, Theorem 5.1](https://math.univ-lyon1.fr/~lass/articles/pub7bergej.pdf): take the squarefree full-set coefficient of the exponential, whose odd-cycle terms carry factor 2). The gap therefore holds for actual unweighted Hamilton counts of every tournament with this exact marked interval overlap bank, including arbitrary overlap multiplicities and triangles on long macro-intervals. It does not constrain other unrelated tournament constructions that lack this bank.

- [Marked Hamilton and odd-cycle compilers](https://github.com/eliottcassidy2000/math/commit/487440876d03015a756a148d7c0bd749e3f7a120): their masks cannot simply be forgotten while retaining the same renewal growth.
- [Unique-cut interval realization](https://github.com/eliottcassidy2000/each-problem/commit/f64abcad6892b8a0b3fcc8ec7311c4da0b19fea5): one particular completion has an exact larger transfer.
- [March dimension axis](https://github.com/eliottcassidy2000/math/blob/1ac13621d47aac3b5b0d5ee322f65bf096fbc26e/07-reflections/the-dimension-axis.md): the named tiling scale and physical completion scale must not be identified.
- [Gilbreath Rule-90 critical pressure](https://github.com/eliottcassidy2000/math/blob/1ac13621d47aac3b5b0d5ee322f65bf096fbc26e/research/gauss-gilbreath-rule90-critical-pressure-zero-monotone-gasket.md): transferable idea is a local guard enabling independent extra block choices, not an arithmetic proof of Gilbreath.

The remaining quantitative question is the infimum of the actual completion growth rate over all exact interval-support banks, for each k. The lower bound above is not asserted sharp.
