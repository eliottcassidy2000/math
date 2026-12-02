# When a binary incidence matrix remembers its tournament

For a tournament with zero-diagonal adjacency matrix $A$, a marking is a permutation $P$ of its vertices for which $B_{ij}=A_{i,Pj}$ is again a zero-diagonal tournament matrix. The identity is always one. This is a choice of which point label belongs with each line label in the split incidence graph.

## A criterion for every tournament

**PROVED.** Write the cycles of $P$ in their given cyclic order. It is a marking if and only if all cycle lengths are odd and the following two conditions hold.

* Inside a cycle of length $d$, $i$ beats $P^k i$ exactly for even $k$ among $1,\ldots,d-1$.
* Between different cycles of lengths $d,e$, label their vertices by $u\bmod d$ and $v\bmod e$. The orientation is a function only of $u+v\bmod\gcd(d,e)$. The choice of origins just translates that table.

Indeed $B+B^\mathsf T=J-I$ is equivalent, using the original tournament condition, to
$$
                    A_{i,Pj}-A_{Pi,j}=[j=Pi]-[i=j].
$$
On different cycles this identifies the entries along $(u,v)\mapsto(u+1,v-1)$, whose orbits have the stated labels. On one nontrivial cycle the diagonal of $B$ gives $A_{i,Pi}=0$. Taking $j=Pi$ gives $A_{i,P^2i}=1$ (which also rules out a two-cycle). For $3\le k\le d$ the recurrence reduces step $k$ to step $k-2$ with the starting vertex advanced by one. Returning to the diagonal forces $d$ odd. Conversely the two displayed conditions give the recurrence for every pair and hence $B+B^\mathsf T=J-I$. In particular, fixed points see each moved cycle uniformly. Cycles of coprime lengths see one another uniformly.

## How often another marking exists

**PROVED.** For a fixed permutation with odd cycle lengths $d_1,\ldots,d_\ell$, exactly
$$
                      2^{\sum_{i<j}\gcd(d_i,d_j)}
$$
labeled tournaments admit that marking. Any even cycle gives count zero. The criterion fixes all within-cycle arcs, and the independent binary choices are exactly the entries of the cross-cycle tables.

For a uniformly random labeled tournament on $n$ vertices, it follows that
$$
 \Pr(\text{a second marking exists})
       =\binom n3\,4^{\,2-n}+O(n^6\,2^{-4n}).
$$
A single three-cycle marking exists on a given support exactly when the triple is a cyclic module. It then has one admissible direction. Its probability is $(1/4)4^{-(n-3)}$. Two distinct such modules are disjoint by the [module argument](../symmetry_growth_fibers_20261201/TOURNAMENTS.md). Their oriented three-cycles together form a marking on six moved sites because the arcs between distinct modules are uniform.

To bound all other permutations, write $k$ for the number of moved sites and $t\le k/3$ for their cycle count. Compared with freely orienting every pair, the loss in independent bits is at least
$$
        (n-k)(k-t)+\binom{k}{2}-k(t-1)/2=(k-t)(n-k/2).
$$
Here $\gcd(d_i,d_j)\le(d_i+d_j)/2$ on distinct moved cycles. At $k=5,6$ the loss is at least $4n-12$, and for $7\le k\le11$ it is at least $5n-O(1)$. At $12\le k\le n/2$ it is at least $kn/2$. For $k>n/2$ it is at least $n^2/6$. Summing with at most $n^k$ permutations of support size $k$ bounds the expected count of all these other markings by $O(n^6 2^{-4n})$. The two-triple markings also bound the pair term in inclusion-exclusion for the leading events. Thus random incidence data almost always determine the common labels, with a quantified first failure.

## The projective lines at seven and eleven

For the Paley matrix of an odd prime $p\equiv3\bmod4$, put $A_{ij}=[j-i\text{ is a nonzero square}]$. **FINITE-EXACT.** At 7 and 11 the full marking set has $p+1$ elements. The incidence symmetries keeping the two shores act on it as $\mathrm{PSL}_2(p)$ on the projective line. Stabilizing one marking leaves the affine translation and square-multiplier group of order $p(p-1)/2$. At 7 these orders are 168 and 21, at 11 they are 660 and 55. Both projective groups are nonabelian simple. Two markings agree at one point-line pair, and their stabilizers intersect in order $(p-1)/2$. The two shared cycles at seven become two simultaneous five-cycles around one fixed point at eleven. The exceptional Paley design groups themselves are classical. [Kantor, *Automorphism groups of designs*](https://pages.uoregon.edu/kantor/PAPERS/AutGpsDes.pdf) · [Incidence and automorphisms of the eleven-point biplane](https://www.matem.unam.mx/~eugenia/papers/paper1.pdf)

Here the projective line can be recovered directly from the bit matrix. The [replay](paley_markings.py) enumerates the compatible bijections by a zero-diagonal and oriented-pair test. Each unordered pair of markings determines the point and line where they agree. These pairs label all nonincidences: the identity and its translates under incidence symmetries give the partition description below, or check directly that the pairs in each point partition have distinct column labels. In the replay, group the pairs by their common row, and separately by their common column. Number the identity marking $\infty$ and the other markings cyclically along the translation orbit. Both $z\mapsto z+1$ and $z\mapsto-1/z$ permute each of the two systems of parts. Consequently they induce incidence automorphisms: a row part and a column part meet exactly at a nonincidence. Their permutation group has $p(p^2-1)/2$ elements by closure and is contained in the projective special linear group, so equals it. Conversely every incidence symmetry acts on the markings and one fixing all markings fixes every row and column part. Independently enumerating the diagonal stabilizer gives group size at most $(p+1)p(p-1)/2$, establishing equality. The two-point projective stabilizer acts on the other labels by square multipliers and is cyclic.

For every prime $19\le p\le103$ with $p\equiv3\bmod4$, the same exhaustive test finds **one marking**. Thus the entire tournament can be recovered from the unmarked binary incidence there. **OPEN here.** Is this uniqueness true at all larger primes? Knowing the automorphism group of a design alone need not rule out a second orbit of markings.

## Keeping one center symmetry at a larger prime

**PROVED.** For every prime $p\equiv3\bmod4$, $p\ge19$, the identity is the only marking commuting with all square multipliers about any one center. Translate that center to zero. A commuting marking fixes zero since the multiplier group has a unique fixed point. Comparing the two arcs incident to zero shows it preserves squares and nonsquares. Thus it acts by scalars $a,b$, one on each orbit, both squares.

Suppose either scalar $c$ differs from 1. Within the corresponding orbit, for every square ratio $u$ outside $\{1,c,c^{-1}\}$ the two cross entries must have opposite quadratic characters. Since $-c$ is a nonsquare, this says
$$
                \chi\big((u-c)(u-c^{-1})\big)=1 .
$$
At $u=c,c^{-1}$ the value is zero, while at $u=1$ it is $-1$. These three arguments are distinct. Writing $Q(u)=(u-c)(u-c^{-1})$, its character sum over the squares is therefore $(p-1)/2-4$. Over the full field the sum is $-1$ for a monic quadratic with distinct roots: counting solutions of $v^2=Q(u)$ after completing the square gives $p-1$ by a nonzero product factorization. Since $Q(0)=1$, separating squares with $(1+\chi(u))/2$ on nonzero $u$ gives
$$
                       \sum_u\chi(uQ(u))=p-7 .
$$
The three roots of $uQ(u)$ are distinct. The elliptic curve $v^2=uQ(u)$ has $p+1$ plus this sum as its point count. Hasse's bound gives $p-7\le2\sqrt p$, impossible at $p\ge19$. This explains the failure of the seven- and eleven-site mechanism at every larger prime, even where unrestricted marking uniqueness is open. [Hasse's bound and proof, Sutherland](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf)

## What the eleven-point design costs in the plane

**PROVED.** The incidence graph of a nontrivial symmetric $2$-$(v,k,2)$ design with $k\ge4$ has no injective planar realization with all incidence edges of length one. This includes the Paley biplane at 11, with its order-660 symmetry, without imposing any geometric symmetry whatsoever.

Write $X_i,Y_j$ for point and block sites. For every two points $i,j$, the two common block sites are the two intersections of their unit circles. Hence $X_i+X_j=Y_a+Y_b$. For each fixed $i$, sum over $j\ne i$. Each neighbor block occurs $k-1$ times, so $(v-2)X_i+\sum_j X_j=(k-1)\sum_{a\sim i}Y_a$. The parameter identity $k(k-1)=2(v-1)$ shows on summing over $i$ that the two shores have the same centroid. Center there. In a symmetric design the dual also has pair parameter two, so in adjacency-matrix notation
$$
            (v-2)X=(k-1)AY,\qquad (v-2)Y=(k-1)A^\mathsf T X .
$$
Now $AA^\mathsf T=(k-2)I+2J$. Elimination on centered coordinates requires $(v-2)^2=(k-1)^2(k-2)$ if the points are distinct. Subtracting the two sides gives $(k-2)(k-3)(k^2-k+2)/4$, positive for $k\ge4$. At $k=3$ the design is the complement-of-singletons design on four points. Its cube incidence graph does embed: take the eight subset sums of three generic unit vectors in the plane, with the cube's three kinds of edges given by changing one summand.

Thus the split of the prime Paley tournament has a planar unit-edge realization exactly at $p=3,7$. At three it is a matching, and at seven it is the [Heawood realization](FANO.md). At eleven the midpoint identity obstructs it. At larger orders any pair of point rows has $(p-3)/4\ge3$ common columns, impossible for two unit circles. The codegree count follows from expanding the two quadratic-residue indicators, or from the parameters of the Paley design. For arbitrary tournaments, counting common neighbors already gives $n\le11$: convexity gives $\sum_j\binom{\deg^-(j)}2\ge n(n-1)(n-3)/8$ and two circles give the upper bound $2\binom n2$. At $n=11$ equality forces all degrees five and all codegrees two, precisely the biplane obstruction. The [finite extremal analysis](SPLIT-LIMIT.md) goes further.
