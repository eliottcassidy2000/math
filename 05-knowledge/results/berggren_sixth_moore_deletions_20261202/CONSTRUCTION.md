# The abelian matching construction stops before degree 57

**PROVED.** In any degree-57 diameter-two Moore graph, the simple graph obtained by contracting **any** perfect matching has no regular abelian automorphism group. Equivalently, this 1,625-vertex, 112-regular quotient cannot be a Cayley graph of an abelian group. More generally, it cannot be a Cayley graph on **any** group with a conjugacy-invariant connection set. No assumption is made that a symmetry of the quotient lifts to the 3,250 physical vertices. The same construction works at the two preceding feasible odd degrees. Petersen has a matching quotient on $\mathbb F_5$, and Hoffman–Singleton has one on $\mathbb F_5^2$ with an explicit parabolic connection set.

The sixth Berggren step counted from $(3,4,5)$ gives $(15,112,113)$. Its middle leg prescribes the matching quotient degree $2(d-1)=112$. The original row $(3,4,5)$ prescribes $d=3$, the next $(5,12,13)$ prescribes $d=7$, and the intermediate first legs $7,9,11,13$ fail the Moore integrality condition. Back-extending the same arithmetic ray to first leg 1 gives the degenerate $(1,0,1)$, $d=1$. The irrational spectral case $d=2$ gives $C_5$ at diameter two. More generally every odd cycle is degree-two Moore for its own diameter, and its odd order precludes a perfect matching. [Triple and cycle conventions](../moore_berggren_fusion_frames_63_20261202/README.md) · [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)

## Two genuine constructions

The Petersen graph consists of a pentagon and a pentagram joined at corresponding vertices. Contract the five spokes and identify the resulting vertices with $\mathbb F_5$. The two step sizes $\pm1,\pm2$ give all four nonzero increments, so the quotient is $K_5$.

Use the standard Hoffman–Singleton coordinates $L(i,x),R(j,y)$ over $\mathbb F_5$. On a fixed left row the increment is $\pm1$ and on a fixed right row it is $\pm2$. A left and a right site are adjacent when $y-x=ij$. Match $L(i,x)$ to $R(i,x+i^2)$. Label that matched pair by $(i,z)=(i,x+i^2/2)$. Within a row the four nonzero vertical increments are available. Across rows $i,j$, the two possible left–right contacts between matched pairs with old phases $x,y$ have $y-x=j(i-j)$ and $y-x=i(i-j)$. In the new phases they give the two differences $\pm(j-i)^2/2$. The quotient is therefore the Cayley graph of $\mathbb F_5^2$ with the 12-element connection set
$$\{(0,v):v\ne0\}\ \cup\ \{(u,\pm u^2/2):u\ne0\}.$$
Each of its five vertical lines induces $K_5$, lifting to an actual Petersen subgraph. [Elkies's Hoffman–Singleton construction](https://people.math.harvard.edu/~elkies/Misc/hsgraph.pdf)

## Two necessary conditions on every matching quotient

Let $R$ be the quotient adjacency for a hypothetical degree-57 Moore graph with adjacency $A$. Distinct matched pairs share at most one physical edge, since two would make a triangle or quadrangle. Thus $R$ is simple of degree 112. Perfect matchings exist in the hypothetical graph. The following two tests use the quotient before any choices of endpoints on its edges. [Matching existence and contraction](../moore_crossing_kuratowski_primitive_triples_20261202/README.md) · [Exact signed reconstruction](../moore57_quadratic_tensors_20261125/PAPER.md)

1. **Small induced sets.** If $t$ chosen pairs induce $e$ quotient edges, their $2t$ physical vertices induce $t+e$ edges. Every distinct pair of physical vertices has at most one route of length one or two. Summing over starting vertices gives $\sum_x\deg(x)^2\le2t(2t-1)$. Hence
   $$1+e/t\le\sqrt{2t-1}.$$
   Equality forces regularity and exactly one route between each ordered pair of distinct vertices. For $t>1$ this is a smaller Moore graph, or the entire graph at $t=1625$. In particular a quotient clique has size at most five, and a five-clique lifts to Petersen. If an induced 13-site set is regular of degree eight, its lift would attain equality, giving a degree-five Moore graph, excluded by Hoffman–Singleton. If a 25-site set is regular of degree 12, its lift attains equality and gives Hoffman–Singleton.
2. **Spectrum.** On the subspace of vectors constant on each matched pair, the orthogonal compression of $A$ is $I+R/2$ in the orthonormal basis of pair indicators. The nonprincipal spectrum of $A$ is $7^{1729},(-8)^{1520}$. Consequently every centered eigenvalue of $R$ lies in $[-18,12]$. The 7-eigenspace intersects the 1,625-dimensional pair-constant space in dimension at least $1729+1625-3250=104$. Every vector of the intersection gives a quotient eigenvector of eigenvalue 12.

## Ruling out all abelian Cayley quotients

Assume that $R=\mathrm{Cay}(G,S)$ for an abelian group $G=P\times C_{13}$, with $|P|=125$, $S=-S$, $0\notin S$, $|S|=112$. Its eigenvalues are the character sums $\lambda_\chi=\sum_{s\in S}\chi(s)$. Each of the 104 required copies of 12 is an individual character. The argument first forces one to use both Sylow factors and then excludes every such character.

**A mixed character is necessary.** A character of exact order 13 cannot have eigenvalue 12. If $C_j$ counts steps with image $j$ under its image map to $C_{13}$, then $\sum_j C_jX^j-12$ would vanish at a primitive 13th root. Its coefficient sum 100 would have to be divisible by $\Phi_{13}(1)=13$.

Let $s_{13}=|S\cap C_{13}|$. Every coset of this subgroup induces a regular quotient subgraph of degree $s_{13}$. The small-set test gives $s_{13}\le8$ and excludes eight. Inverse symmetry makes $s_{13}$ even, so $s_{13}\le6$. Orthogonality on $P$ gives
$$\sum_{\substack{\chi\in\widehat P\\\chi\ne1}}\lambda_\chi=125s_{13}-112\le638.$$
If only pure characters supplied the 104 copies, all would therefore be among these 124 characters. Their sum would be at least $104\cdot12-20\cdot18=888$. This contradiction forces a character of mixed order $5^a13$, $a\ge1$, attaining 12.

**A mixed character forces a Hoffman–Singleton partition.** Push $S$ to the cyclic image $C_{5^a}\times C_{13}$, with multiplicities $C_{ij}$. The centered count $C-12\delta_{00}$ vanishes in Fourier space at **all** primitive characters of this image, since the given primitive character vanishes on that difference and the coefficients are rational. Put $b=5^{a-1}$. Applying a first difference of step $(b,0)$ and one of step $(0,1)$ annihilates every imprimitive Fourier mode. Evaluating the result at zero gives
$$C_{00}-C_{b,0}-C_{0,1}+C_{b,1}=12.$$
Indeed an imprimitive mode has first character order dividing $5^{a-1}$ or trivial second character. For $a\ge2$ each image cell contains at most $125/5^a\le5$ steps, so the left side is at most ten. Thus $a=1$.

The kernel $K$ now has 25 vertices. Put $c=C_{00}$, $U=\sum_{j\ne0} C_{0j}$, $V=\sum_{i\ne0} C_{i0}$. Inverse symmetry makes $c,U,V$ even. The small-set test gives $c\le12$. On $C_5\times C_{13}$ every mixed nontrivial character is primitive, hence $C-12\delta_{00}$ is a sum of a row function and a column function. In particular
$$C_{ij}=C_{i0}+C_{0j}+12-c\qquad(i,j\ne0).$$
Summing yields $112=576-47c+5U+13V$. Nonnegativity requires $c\ge10$. At $c=10$ the equation is $5U+13V=6$, impossible. At $c=12$, $5U+13V=100$ implies $5\mid V$ and $V$ is even, giving $V=0$, $U=20$.

Every coset of $K$ therefore lifts to an induced 50-vertex Hoffman–Singleton graph, because its degree-12 quotient attains the small-set bound. A physical vertex outside one such graph touches it at most once. Two adjacent neighbors would give a triangle and two nonadjacent ones already have their common neighbor in the induced graph. Thus between two lifted cosets the physical contacts are a matching. From each pair at most two quotient edges go into a specified different coset. Writing $w_j=C_{0j}$ for $j\ne0$ and $w_0=0$, we have
$$w_j=w_{-j}\in\{0,1,2\},\quad\sum_j w_j=20,\qquad C_{ij}=w_j\quad(j\ne0).$$

**The 13 remaining coordinates conflict with the spectral bound.** Let $W$ be the symmetric circulant on $C_{13}$ with entries $W_{ij}=w_{j-i}$. A nonconstant character of $C_{13}$ has quotient eigenvalue $12+5\mu$, where $\mu$ is its eigenvalue for $W$. Hence $W$ is negative semidefinite on the centered space. If $w_j=0$ for some $j\ne0$, the centered vector $e_0-e_j$ has quadratic value $-2w_j=0$ and must lie in the kernel of $W$ there. The rows at $0,j$ are then equal. Since $j$ generates $C_{13}$, all $w$ would equal $w_0=0$, contradicting their sum.

Thus four nonzero offsets have weight one and eight have weight two. If $T$ is the four-element set of weight-one offsets, and $B$ its unweighted Cayley adjacency on $C_{13}$, then $W=2(J-I)-B$. The least eigenvalue of $B$ must be at least $-2$. Up to scaling the offsets are $\{\pm1,\pm b\}$ for $b=2,3,5$, since one may also invert the ratio or change its sign. In the table the integer vectors give negative values of $v^{\mathsf T}(2I+B)v=2\sum_i v_i(v_i+v_{i+1}+v_{i+b})$, with indices modulo 13.

| $b$ | $v$ in cyclic order | Quadratic value |
|---|---|---:|
| 2 | $(2,-1,-1,2,0,-2,1,1,-2,0,2,-1,-1)$ | $-4$ |
| 3 | $(1,-1,1,-1,1,0,0,0,0,1,-1,1,-1)$ | $-10$ |
| 5 | $(1,-1,1,-1,1,0,0,0,0,1,-1,1,-1)$ | $-4$ |

This rules out the forced mixed character and proves the theorem. The obstruction concerns the support on contracted pairs. Even a construction assigning completely asymmetric endpoints to an abelian Cayley support is excluded. Quotients of other types still need compatible endpoint choices, and existence at degree 57 remains open.

## Conjugacy-invariant steps fail on every group of order 1,625

The two mixed-character arguments above only used a surjective homomorphism to a cyclic image, the cardinalities of its cells and the fact that cosets induce regular quotient subgraphs. They therefore exclude eigenvalue 12 at every mixed **linear** character even for a nonabelian Cayley group. The pure order-13 character exclusion applies unchanged.

Every group of order $5^3\cdot13$ is a direct product $P\times C_{13}$. Indeed the number of Sylow 5-subgroups divides 13 and is one modulo 5, and the number of Sylow 13-subgroups divides 125 and is one modulo 13. Both numbers are one. Suppose $P$ is nonabelian and the connection set is a union of conjugacy classes. Then $Z=Z(P)$ has order five, since a cyclic central quotient would force commutativity. The quotient $P/Z$ of order 25 is abelian, so $[P,P]=Z$. Each noncentral conjugacy class is a full coset of $Z$. Its size is five, since the centralizer contains both $Z$ and a noncentral element and is proper.

In any nonlinear irreducible complex representation of $G$, the central $Z$ acts by a nontrivial scalar character. Otherwise the representation would factor through the abelian $G/Z$. The sum of the representation matrices over a full coset of $Z$ consequently vanishes. Thus a conjugacy-invariant connection set contributes, on such a representation, just the scalar character sum of its central steps $T=S\cap(Z\times C_{13})$. The center has order 65. Its cosets induce degree $|T|$, so the small-set bound gives $|T|\le 2(\sqrt{129}-1)<21$. Also $|T|$ is even.

The central character is nontrivial on $Z$. If it is nontrivial on $C_{13}$ as well, subtracting $12\delta_{00}$ and using the mixed difference on the two central coordinates would require an alternating sum of four zero-one entries to equal 12. If it has order five, the same cyclotomic argument as for the pure order-13 character gives $|T|\equiv12\pmod5$. A character sum of 12 requires $|T|\ge12$, so the only even possibility through 20 is $|T|=12$. All its twelve unit-modulus summands must then equal one. This puts all twelve steps in $C_{13}$, contradicting $s_{13}\le6$.

Thus no nonlinear representation supplies 12 either. Only the nonprincipal linear characters trivial on $C_{13}$ remain, and there are $|P/[P,P]|-1=24$ of them. This falls short of 104. In particular any Cayley support still under consideration would require a nonabelian $P$ and would have to distinguish elements of at least one noncentral conjugacy class. This statement imposes no symmetry restriction on the endpoint choices inside the matched pairs.

**A test for the remaining nonabelian supports.** Even without conjugacy invariance, any Cayley quotient must have multiplicity **at least 240** at eigenvalue 12. Indeed the 125-dimensional space of functions constant along $C_{13}$ has adjacency trace $125s_{13}$: its diagonal entries count precisely the steps in that subgroup. After removing the principal eigenvalue the trace is at most 638, so at least one required 12 lies outside it by the same 888 bound. All linear characters there are excluded above. The surviving representation is therefore nonlinear and its central character is nontrivial on both $Z$ and $C_{13}$.

For completeness the nonlinear representations of $P$ have degree five. Two noncommuting elements whose commutator generates $Z$ act by matrices commuting up to a primitive fifth root of unity. The eigenvalues of either matrix therefore occur in five-element orbits, so the dimension is at least five. Galois twisting supplies four distinct nonlinear representations from the four possible nontrivial central characters on $Z$. Together with the 25 linear characters their squared dimensions already give $25+4\cdot5^2=125$, exhausting the regular representation. For $G$ extend these representations by scalar characters on $C_{13}$. A mixed central character has order 65 and 48 Galois conjugates. Twisting a representation preserves the integer eigenvalue 12 of its connection sum, and these 48 twists are inequivalent by their restrictions to the center. Each degree-five representation occurs five times in the regular representation. Thus each of the 48 corresponding $5\times5$ matrices $12I-\sum_{s\in S}\rho(s)$ must be singular, yielding the claimed 240 copies. The matrices offer a further exact rejection test for an explicit asymmetric step set.

## The 13 layers of any remaining Cayley construction are prescribed

For arbitrary $S$ in the remaining nonabelian case put $n_b=|S\cap(P\times\{b\})|$. Up to scaling the $C_{13}$ coordinate the **only** possibility is
$$n_0=2,\qquad n_1=n_{-1}=5,\qquad n_b=10\quad(b\ne0,1,-1).$$
Each Sylow-5 layer thus induces a union of cycles: the two internal steps are an inverse pair, of order five or 25. Every vertex has exactly five contacts in each of its two neighboring layers in the 13-cycle of smaller weights, and ten in each of the other ten layers.

**Proof.** Let $\theta$ range over all nontrivial characters of $C_{13}$. The Galois argument just proved shows that 12 is an eigenvalue in every $\theta$ block of the regular representation. In the 125-dimensional regular matrix representation of $P$ let $L_x$ be translation by $x$. Thus
$$\det\left(12I-\sum_{(x,b)\in S}\theta(b)L_x\right)=0.$$
Reduce this identity modulo a prime above five in the ring of 13th cyclotomic integers. The regular representation of a finite 5-group in characteristic five admits a flag with all diagonal characters trivial. Indeed a central element of order five is unipotent and has a nonzero invariant fixed space; induction on the group order produces a common fixed vector there, and passage to the quotient representation continues the flag. The reduced determinant is therefore $(12-\sum_b n_b\bar\theta(b))^{125}$. All the nontrivial 13th roots remain distinct in characteristic five, and at one the difference polynomial $\sum_b n_bX^b-12$ vanishes as well, since $112-12=100$. Its degree is at most twelve, so it is identically zero modulo five. Hence $n_0\equiv2$ and $n_b\equiv0$ for $b\ne0$ modulo five.

The 13-cell quotient has centered eigenvalues in $[-18,12]$. Their sum is $13n_0-112$, giving $n_0\le19$; inverse symmetry makes it even. Thus $n_0=2$ or 12. Set $n_b=5w_b$ for $1\le b\le6$, using $n_{-b}=n_b$. The $w_b$ are nonnegative with $\sum w_b=(112-n_0)/10$. For an exact short test of all such tuples take the centered integer vector
$$v=(2,2,1,0,-1,-1,-2,-2,-1,-1,0,1,2),\qquad h_i=\sum_t v_t v_{t+i}.$$
Testing its six unit-scaled copies against the Rayleigh bounds requires
$$-18h_0\le n_0h_0+10\sum_{b=1}^6 w_bh_{jb}\le12h_0\qquad(1\le j\le6),$$
with subscripts modulo 13. At $n_0=12$ none of the 3,003 tuples passes. At $n_0=2$ six of 4,368 pass, precisely the permutations of $(1,2,2,2,2,2)$. They meet the full centered spectral limits as well: their eigenvalues are $-8-10\cos(2\pi j b/13)$ at the exceptional offset $b$ for $1\le j\le12$. The forced layer counts and the mixed character singularity are necessary tests. No physical Moore graph or admissible full Cayley support is supplied for these surviving nonabelian steps.

Run `python3 -B construction_check.py` here. It constructs the 50-vertex graph, checks all 1,225 vertex pairs for the Moore property and all 300 distinct matched pairs for the parabolic connection rule. It also checks the 65-cell count, the 15 possible inverse-closed four-step subsets on $C_{13}$ all three negative quadratic forms, and every integer candidate for the nonabelian 13-layer quotient. [Exact replay](construction_check.py)
