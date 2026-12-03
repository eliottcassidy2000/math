# Two consecutive budgets and the 210 Fano flag pairs

## Two different inverse problems

**PROVED.** If an integer $e$ is a budget for independently orientable pairs, the largest tournament it can accommodate has
$$c(e)=\max\{n:\tbinom n2\le e\}=\left\lfloor\frac{1+\sqrt{1+8e}}2\right\rfloor$$
sites. Thus $c(24)=c(25)=7$ with 3 and 4 slots left over, and $c(210)=c(211)=21$ with 0 and 1 left over. In fact $21=\binom72$ and $210=\binom{21}2$. These are the two established gaps in ordinary path count. To exclude those heights requires an independent tournament argument. The capacity map alone treats every order $n$ alike, with $n$ consecutive budgets in its fibre. [THM-1370, exclusion of the two ordinary heights](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Earlier seven-site flag calculation](../seven_vertex_tiling_gaps_paley_flags_20261130/README.md)

If instead $(t,e,e+1)$ must be a Pythagorean triple, the necessary and sufficient condition is $t^2=2e+1$. For any odd $t\ge3$ this selects $e=(t^2-1)/2=\binom t2+(t-1)/2$, exactly the middle budget of the capacity fibre. In particular the three genuine triples are $(17,144,145),(19,180,181),(21,220,221)$. The pair $(176,177)$ is inside the 19-site capacity fibre but decodes to $353$ upon taking the difference of squares. The pair $(210,211)$ is at the start of the 21-site fibre and decodes to $421$. The pair $(24,25)$ belongs to both encodings for 7. Thus the listed numbers admit a uniform tournament interpretation, with a specific reason for the discrepancies in the geometric interpretation.

## Physical switches at the literal pair and its Pythagorean correction

**FINITE-EXACT.** There is an eight-site arc reversal from 421 to $441=21^2$, and another from 353 to $361=19^2$. Index the 28 pairs lexicographically from zero. A set bit means the larger site beats the smaller. Mask 17,067,042 has height 421; switching pair $(1,4)$ gives 441. Mask 4,587,937 has height 353; switching $(0,4)$ gives 361. Across one representative of each ordinary eight-site class there are respectively 16 and four such arc choices, counting arcs individually. Eight is the least possible order for either switch. Seven-site heights have maximum 189 and a source can pad smaller orders. [Class archive](../a000568_intransitivity_families_20261026/data/classes_n8.tsv)

There is also an **all-receiver-order obstruction** for the established family of balanced switches. Fix one of the 26 signatures $(a,b,e,d)$ realized by a strong donor of order at most seven, with one internal reversal preserving its height $a$ and response $b$ while increasing its marked ending count from $e-d$ to $e$. Use the one-contact ordered join to any receiver marked at $v$. Write $h$ for its path count, $s$ for its marked starting count and $r$ for its split response (sum over pieces ending at $v$, times the complementary path count). The lower endpoint is $ah+br-es$ and the difference is $ds$. [Neutralized contact formula](../chanpak_endpoint_product_tournament_switch_20261202/README.md) · [Enumeration of donor signatures](../chanpak_absolute_entropy_27_31_33/tail_targets.py)

**PROVED with finite exact base.** Over **all** receiver tournaments, the positive drops in this architecture can land on precisely 31 of the 122 primes through 674:

$$
37,43,61,89,127,131,139,149,157,193,239,283,311,337,353,367,
439,457,461,467,503,523,557,569,571,577,587,607,631,647,653.
$$

For the reduction, $s>0$ forces the mark into the first strong component $C$. Write the receiver as the ordered sum of $C$ and a suffix $D$. Ending at $v$ in a split prevents the first piece of the split from meeting $D$. Consequently $h,r,s$ are exactly their values on $C$ multiplied by $H(D)$, and the landing factors by $H(D)$. Also $b\ge e$ and $r\ge s$ by the singleton term and removal of a marked endpoint. Thus the landing on $C$ is at least $aH(C)>1$. A prime landing forces $H(D)=1$ and one can delete $D$ entirely. The sole donor signature of height below 15 is $(9,9,3,2)$, which always lands at a multiple of three of size at least nine. The remaining donors have $a\ge15$. Hence a prime below 675 forces $H(C)<45$. The minimum strong height at order eight is 45 and the minimum is nondecreasing with order, so $|C|\le7$. The empty suffix realizes all remaining admissible candidates. Enumerating the 2,719 rooted strong representatives (one representative per ordinary class, one mark per vertex) in that range against the 26 donor signatures yields the list. [THM-1370, monotone strong floor and order-eight minimum](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

In particular **neither 211 nor 421** can be the lower height in this balanced donor family, at any positive gain, regardless of the order or form of the receiver. Thus the same-product simultaneous landing on $p$ and $7p$ fails here for each prime. The literal $441\to421$ switch above witnesses the boundary of the donor restriction.

## An intrinsic orientation of exactly 84 of the 210 slots

Let $G=\mathrm{GL}(3,2)$, of order $(8-1)(8-2)(8-4)=168$, act on the Fano plane. Given two different points, take their line and its third point. This is a $G$-equivariant bijection from the 21 pairs to the 21 incident point-line flags. A point stabilizer has order 24, while a flag stabilizer has order eight. In fact the point stabilizer acts faithfully on the four points off a line in the dual model, giving $S_4$. Also the 48 elements of order seven split into two conjugacy classes of 24. Indeed the centralizer of a Singer generator is the cyclic group of order seven (a commuting linear endomorphism is multiplication by a field element in $\mathbb F_8$), and its normalizer includes the order-three field automorphism. Writing the two possibilities as a 24-element orbit and its optional empty mark gives 25 possibilities. This marking is a counting choice.

For two different flags $(p,L),(r,M)$, the 210 slots break up as follows. These are orbits for the linear collineations, preserving the point and line types separately.

| Relative position | Unordered pairs | An element of $G$ swaps their ends |
|---|---:|---|
| Same point | 21 | Yes |
| Same line | 21 | Yes |
| Exactly one of $r\in L$, $p\in M$ | 84 | No |
| Neither incidence | 84 | Yes |

**PROVED more generally.** In $\mathrm{PG}(2,q)$ write $f=(q^2+q+1)(q+1)$ for the number of flags. The corresponding counts are $fq/2,fq/2,fq^2,fq^3/2$. From a fixed flag there are $q$ other flags of either coincident type. The oriented relation
$$ (p,L)\longrightarrow(r,M)\quad\Longleftrightarrow\quad r\in L,\ p\notin M $$
gives $q^2$ outgoing and $q^2$ incoming flags. The remaining $q^3$ are opposite. The group $\mathrm{PGL}(3,q)$ is transitive on each ordered type. For the one-crossing type pick as a projective basis $p,r$ and any point of $M$ other than $r$; the configuration is then determined by this basis. For opposite flags use the three noncollinear points $p,L\cap M,r$. The two coincident types follow by choosing two sites on a fixed line and a third off the line, or by duality. Swapping an opposite or coincident pair preserves its ordered type, hence some collineation effects the swap. Swapping the one-crossing pair interchanges its two ordered types. Consequently that one orbit, of size $fq^2$, is the maximum domain admitting a collineation-invariant strict orientation, with precisely two choices there. At $q=2$ this specifies 84 arrows and leaves 126 ties. The 210 possible one-slot marks and the empty mark give 211 elements.

## Completing the Fano relation to a tournament

The directed Fano relation itself has 3,934,896 Hamiltonian paths. To complete all 210 pairs one must give up some symmetry. Every tournament automorphism group has odd order since an involution would swap the ends of an arc. Thus the retained subgroup of $G$ has order at most 21. This maximum is attainable. Label Fano points by $\mathbb Z/7$, with lines the translates of $\{0,1,3\}$. The affine maps $x\mapsto ax+b$ with $a\in\{1,2,4\}$ form a subgroup $F$ of order 21 preserving the lines. Its orbit on a flag has size 21 because its stabilizer lies in a group of order eight. It acts regularly.

Every subgroup of order 21 is the normalizer of its unique Sylow seven. There are eight Sylow sevens: the two conjugacy types of Singer generators each have 24 elements, and each subgroup contains six generators. Equivalently each order-seven element acts irreducibly, is conjugate to multiplication by a primitive element of $\mathbb F_8$, and Frobenius identifies the three roots of each irreducible cubic. Fix one $F$. The images of the 126 unresolved pairs break into six free orbits of size 21, because no nonidentity translation of a regular odd group fixes an unordered pair. They can be oriented independently. Hence exactly $2^6=64$ tournaments complete the chosen directed relation with that $F$ retained, or **512** labelled completions as $F$ varies. A completed board cannot contain two different such subgroups in its collineation stabilizer, by the order bound.

**FINITE-EXACT.** At one fixed $F$ there are $2^{10}=1,024$ invariant full tournaments when all ten inverse pairs of the Cayley group may be oriented freely. Up to arbitrary relabelling and global converse they have **16 classes**, each distinguished by its ordinary Hamiltonian path count. The 64 completions extending the prescribed 84 arrows give nine classes distinguished the same way.

| Class of boards on the 21 flags | Boards at one $F$ | Heights | Minimum | Maximum |
|---|---:|---:|---:|---:|
| All $F$-invariant | 1,024 | 16 | 122,621,591,397,459 | 123,671,298,290,967 |
| Extend the one-crossing relation | 64 | 9 | 123,345,610,052,091 | 123,671,298,290,967 |

The gcd of all 16 heights is exactly 21. The free $F$-action on directed Hamiltonian paths accounts for that divisor. The census computes the counts on subsets ending at the identity. After deleting that last vertex and choosing the predecessor $g$, left multiplication by $g^{-1}$ makes the predecessor the identity of a smaller copy of the same problem. This uses $2^{20}$ values per board. Conjugation in the 42-element affine group and converse give 16 equivalence classes of the options. The distinct heights supply the matching lower bound even after arbitrary relabelling. For the original seven points the Paley orientation with differences $\{1,2,4\}$ has 189 paths. In particular a symmetry group or a vertex set of size 21 has a very different role from a tournament with 21 paths.

Reproduce with **python3 -B pairs_check.py** from this directory (NumPy and nauty's gentourng). The orbit check independently enumerates all 168 Fano collineations. [Checker](pairs_check.py)
