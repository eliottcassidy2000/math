# After the common five-shift, which symmetries are left?

**PROVED for all $r\ge1$.** The concurrent [two-even-word construction](tournament-five-alternating-module.md) gives 52 affinely marked tournament types as $W^2/C_5$. Its normalizer calculation leaves open whether extra permutations appear for a structure on the quotient. Here is one intrinsic adjacency for which the full question has an answer. It comes from the [five-frame graph and binary differential](quillen-five-frames-and-binary-matrix-ranks.md), and does not require the phase encoding to preserve ordinary arc flips.

Let $W=\mathbf F_2^5/\langle11111\rangle$. This is canonically the even-word space by choosing the even representative. The images of the five unit vectors are a frame. On $W^r$ take edges given by adding a frame vector in one track. Divide by adding a common shift to the **site names** in $\mathbf F_5$ on every track. Write $Y_r$ for the simple undirected graph on the resulting orbits. We discard loops and forget multiplicities. Separately we retain the binary operator induced on invariant functions when computing rank.

**Results.** Put $n_r=(16^r+4)/5$. For $r\ge2$,

$$
\begin{aligned}
\mathrm{Aut}(Y_r)&=(\mathbf F_5^r/\langle\mathbf1\rangle)\rtimes
                    (\mathbf F_5^\times\times S_r),\\
\ell(\mathrm{Aut}(Y_r))&=\max_x\lambda(\mathrm{Aut}(Y_r),x)=v_5(r!),\\
Y_r\text{ is even}&\quad\Longleftrightarrow\quad r\equiv0,3\pmod4 .
\end{aligned}
$$

Exactly one of $Y_r$ and its complement is even. Before quotienting, the pointwise chain length was $r+v_5(r!)$ everywhere. The quotient removes exactly the $r$ internal alternating steps from the maximum. The base case $Y_1$ is a triangle with a pendant vertex, of automorphism order two, with the same parity and chain conclusions.

## Recovering the tracks and the affine law

Use the **smaller** representative of each word, a subset of size 0, 1 or 2. A generator toggles a site and takes the smaller representative again. In particular a pair may move sideways exactly to a disjoint pair. A nonempty track has no shift stabilizer. Thus only the origin is fixed by the five-shift, giving $n_r$ orbits. The origin has degree $r$ and is intrinsic. To see uniqueness, from a nonzero vertex each empty track offers five distinct moves. On each nonempty track there is a downward move, and on a singleton there are two or more upward choices. Distinct changed sizes give disjoint lists. With at least two nonempty tracks a pair has two distinct downward moves since the other track fixes the shift. This proves strict inequality. Distance from the origin is the sum of sizes, by toggling one site at a time.

The first shell names the tracks. In shell two the vertices with a single predecessor are the two pair types in each track, indexed by separation up to sign. The vertices with two predecessors in tracks $i,j$ form a five-set parametrized by $\delta=x_j-x_i$. More generally the tracks in use are exactly the first-shell vertices lying on shortest paths to the origin. With at least two tracks in use their sizes are determined by taking the maximum size on each track among immediate predecessors, inductively.

After fixing track names, two different values of $\delta$ have a unique joint successor with sizes $(2,1)$ in those tracks. Taking the second singleton as origin gives the first pair uniquely. Its separation, read from the pure pair predecessor, is $\pm(\delta-\delta')$. Using sizes $(1,2)$ reads the same separation on the other track. Thus all track permutations of the **two types** agree. Each permutation on a five-set preserves the pentagon or exchanges it with its complement. Such a permutation is $\delta\mapsto a_{ij}\delta+b_{ij}$ since the dihedral symmetries give the ten preserving maps and doubling exchanges the two graphs.

Three singletons enforce $\delta_{ik}=\delta_{ij}+\delta_{jk}$ for every pair of input differences. Comparing coefficients forces the same multiplier $a$ throughout and $b_{ij}=b_j-b_i$. With two tracks one affine map already suffices. These actions are realized by trackwise $x_i\mapsto ax_i+b_i$ and common translations are precisely the redundancy. Nothing else acts upstairs on the distance layers. A vertex with only singletons is specified by its differences. For a vertex with a pair and another occupied track, keep the other tracks in one fixed representative. The two predecessors deleting a site from the pair then identify both sites uniquely. This induction proves the full group formula.

The normal subgroup of shifts and multipliers is solvable. An $A_5$ step projects to a step in $S_r$ because its intersection with this normal subgroup has solvable normal image in $A_5$, hence trivial image. This bounds $\ell$ by $v_5(r!)$. On the all-singleton orbit the shifts act regularly and track permutations act faithfully on their differences (the images of the coordinate vectors modulo the diagonal are distinct). Keep the shifts and pull back the recursive chain of five-block permutations in [Theorem 1](quillen-five-frames-and-binary-matrix-ranks.md). This gives the lower bound for $\lambda$. At the origin $\lambda=0$.

## The parity correction comes from two tracks

Use von Brömssen's edge sign as in [Royle et al.](https://link.springer.com/article/10.1007/s10801-022-01197-0). For any automorphism the negative factors are precisely the even **vertex** cycles with an edge joining antipodal points, one factor per such cycle. Indeed, follow an edge orbit until first return. Its accumulated sign is negative just when the ends are exchanged, which happens exactly on the antipodal edges of one even cycle.

Shifts have odd order. A track transposition has positive edge sign. To see this, an exchanged pair of adjacent vertices must have equal track sizes, so the move is between disjoint pairs. A move outside the two transposed tracks would force the alignment shift to be zero by applying the swap twice on the two tracks if occupied, or else the transposition would fix the vertex. For a move in either transposed track, a zero shift gives no change since the other track must agree. Thus only these two tracks are occupied and they are pairs of the same type. Write their centers as $0,c$ and half-separation as $\pm d$. Swapping negates $c$. The pairs centered at $c,-c$ are disjoint exactly when $c=\pm d$ (exclude $c=0,\pm2d$). This gives one exchanged edge per type and two in all.

It remains to count negative cycles of $g$, multiplication of all site names by 2. Its square reflects the sites. A class fixed by reflection has a unique representative with all occupied centers at zero, except that the empty word already has a unique representative. Each track can be empty, a singleton or one of two centered pair types.

* On a 2-cycle the endpoints are adjacent precisely for one centered pair and otherwise only empty tracks or centered singletons. Doubling swaps the pair types, which are disjoint at center zero. This gives $r2^{r-1}$ cycles.
* On a 4-cycle compare a vertex with its reflection. To be adjacent, outside one moving pair all other occupied centers must coincide. At least one such other track is needed or reflection fixes the class. Center them at zero. The moving pair has center $c=\pm d$ by the disjointness test. Its four choices form a full cycle under doubling, while the other centered tracks also move by doubling. Counting with the moving track marked gives $r(4^{r-1}-1)$ cycles.
* **Overlap.** Two choices of moving track are possible only when just those two are occupied. A third occupied center would fix the same alignment in both tests and prevent either change. With two pairs their center difference must equal both half-separations up to sign. This means equal type and difference $\pm d$, exactly four classes or **one** 4-cycle per unordered track pair. Subtract $\binom r2$.

The exponent of the sign is therefore
$r2^{r-1}+r(4^{r-1}-1)-\binom r2\equiv r(r+1)/2\pmod2$.
For the complement multiply by the sign on the complete graph, the vertex sign. A track swap fixes $(16^{r-1}+4)/5$ classes (the shift must be zero), hence is even on vertices for $r\ge2$. The numbers fixed by $g,g^2$ are $2^r,4^r$. Thus $g$ has $(4^r-2^r)/2+(n_r-4^r)/4$ even vertex cycles, odd for every $r\ge1$. This proves the complementary assertion. In particular **the graph on 52 tournament types is odd**. Its 238 edges give 1,088 edges in the even complement. There is no conflict with counts of tournaments on five vertices.

## The quotient matrix and $K_{63}$

On functions constant on each shift orbit use the restriction $B_r$ of the binary adjacency plus $(r\bmod 2)I$ on the original product. An entry counts the generators carrying a **fixed representative** to the target orbit, modulo two, with that diagonal adjustment. This need not be simple adjacency on $Y_r$. For example two ways to reach a pair type from a lone singleton cancel.

**Rank formula.** We have $B_r^2=0$ and

$$
h_r=\dim(\ker B_r/\mathrm{im}\, B_r)=\frac{4^r+4(-1)^r}{5},\qquad
\operatorname{rk}_2 B_r=\frac{n_r-h_r}{2}.
$$

Taking shift invariants commutes with homology. Summing the five translates is a projection in characteristic two, so an invariant class has an invariant representative and an invariant boundary has an invariant preimage. On one frame the four fixed coordinates, ordered as origin, singleton, pair types, give two all-ones two by two blocks for the differential. Its homology is zero. The four-dimensional full homology from [Theorem 4](quillen-five-frames-and-binary-matrix-ranks.md) thus has no invariant vector. Over $\mathbf F_{16}$ the shift diagonalizes with each nontrivial fifth root once, since squaring permutes these four roots transitively. Tensor products of cycles induce the homology isomorphism in that proof and respect the shift. Hence $h_r$ counts $r$ nonzero residues modulo five summing to zero. Every nonzero partial sum has one closing letter and zero has none, giving $h_r=4^{r-1}-h_{r-1}$ with $h_0=1$.

Identify each track with $\mathbf F_{16}$ by evaluation at a fifth root, and choose a basis of $\mathbf F_{16^r}$ over $\mathbf F_{16}$. The common shift becomes scalar multiplication by that root. By [Quillen's formula](https://homepages.math.uic.edu/~mholmb2/Ktheofin.pdf#page=1), after choosing a cyclic isomorphism the vertex set becomes

$$
\{\text{origin}\}\ \sqcup\ K_{8r-1}(\mathbf F_2)/K_{8r-1}(\mathbf F_2)[5].
$$

The denominator means the subgroup killed by 5. It has order five even when the numerator has higher 5-adic valuation. The graph remembers the frame basis, which the abstract cyclic quotient forgets. At $r=8$ this gives $1+4294967295/5=858993460$ vertices, an even graph, maximum chain length **one** down from **nine**, $h_8=13108$ and binary rank $429490176$. At $r=2$ the two original alternating steps disappear completely.

**FINITE-EXACT.** Run `python3 04-computation/experiments/clebsch_common_shift.py --four --nauty` for the [check](../04-computation/experiments/clebsch_common_shift.py) through four tracks. The optional order check uses pynauty. Omit both flags for a quick standard-library test through three.

| $r$ | vertices | edges | negative 2-cycles | negative 4-cycles | rank $B_r$ | group order |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 4 | 1 | 0 | 2 | 2 |
| 2 | 52 | 238 | 4 | 5 | 24 | 40 |
| 3 | 820 | 6102 | 12 | 42 | 404 | 600 |
| 4 | 13108 | 130996 | 32 | 246 | 6528 | 12000 |

