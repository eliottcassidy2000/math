# Ten divisor fibres distinguish the nines and give a two-port flip

A five-site tournament with a marked Hamiltonian path has six free arcs. Folding one mirrored pair and forgetting the two fixed tiles produces a divisor of $p^2qr$. Over the ten proper nontrivial divisor labels, the **numbers of distinct Hamilton path counts are exactly 2, 3 and 4**. Two fibres contain five different converse classes. In each, the only collision is the two nines. Their exchange leads to a physical arc with gain two on infinitely many larger tournaments.

The divisor labels here refer to the ten fibres of [THM-4733, divisor plane and tiling cube](../../../01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md). The ten complementary pairs of labelled three-edge graphs on four vertices provide another established model of ten, using a different involution. The bounds below concern the stated fibre statistic. A conjectured extremum for another graph statistic requires a map preserving that statistic. [Earlier tetrahedral correspondence](../session17_prime_shapes_20261020/PRIME_BALANCE_TETRAHEDRAL_BRIDGE.md)

## Two fixed tiles recover the missing information

**FINITE-EXACT.** Use the October atlas. The base path runs from 5 down to 1. A set bit reverses the default downward arc. In increasing bit order the six free arcs are $(5,1),(4,1),(3,1),(5,2),(4,2),(5,3)$. Write their bits $(x,b,u,c,y,v)$, respectively. For distinct primes $p,q,r$ the fold sends a board to $p^{u+v}q^b r^c$. A converse class here means the orbit of an ordinary isomorphism class under reversal of all arcs. The height $H$ is the number of directed Hamilton paths. [Five-site board-to-owner atlas](../merged_metagraph_black_quotient_bridges_20261020/census_n5.json)

| Divisor | Distinct heights of all lifts | Number of heights | Number of converse classes |
|---|---|---:|---:|
| $pqr$ | 9, 11 | 2 | 2 |
| $q,r$ individually | 5, 11, 13 | 3 | 3 |
| $p^2q,p^2r$ individually | 11, 13, 15 | 3 | 3 |
| $p$ | 3, 5, 9, 13 | 4 | 4 |
| $qr,p^2$ individually | 9, 11, 13, 15 | 4 | 4 |
| $pq,pr$ individually | 5, 9, 13, 15 | 4 | 5 |

The weights 2, 3 and 4 occur on one, four and five labels, respectively. The two exceptional labels are exactly the fixed points of divisor complement followed by exchange of $q,r$. They satisfy $u+v=b+c=1$. Set $s=[u=b]$. A lift has height nine exactly when $x=s$. Then $y\ne s$ selects the nine with one blue tiling, labeled $C_3$, and $y=s$ selects the nine with three blue tilings, labeled $C_2\times C_2$. If $x\ne s$, then $s=1$ gives height five, and $s=0$ gives $13+2y$. The two possible values of $s$ give the two possible alignments of the moved tile pairs. Over each central divisor the four assignments of $x,y$ to each alignment give eight lifts, with two representatives of each nine. The torsion labels refer to the earlier exact subgroup-color assignment. [Torsion triple and blue neighborhoods](../chanpak_shared29_midpoint_20261129/ARITHMETIC.md)

At $pr$, masks $12,28,13,29$ have heights $9,9,13,15$. The first pair and the last pair differ in the same arc $(4,2)$. The vertical board move changes only $(5,1)$. Thus the shared height can hide an arc which acquires gain two when the outside orientation changes. After the following substitution the horizontal move remains one physical arc. The vertical move changes the orientation between two whole blocks.

## A determinant controls the gain for arbitrary tournaments

**PROVED, with finite coefficients.** Replace site 1 by any nonempty tournament $A$ and site 5 by any nonempty tournament $B$, orienting all inter-block arcs as in the board. Write $P_i(A)$ for the number of ordered lists of $i$ nonempty directed paths partitioning $V(A)$. In particular $P_1(A)=H(A)$. Let $h_m$ be the resulting Hamilton path count at mask $m$, and put
$$
 D=P_2(A)H(B)-H(A)P_2(B).
$$
Then
$$
 h_{28}-h_{12}=D,\qquad h_{29}-h_{13}=D+2H(A)H(B).
$$
Thus two blocks with identical two-path to one-path ratios leave the lower arc neutral. If either difference is $\pm2$, the two Hamilton counts $H(A),H(B)$ must be coprime, since their odd gcd divides both differences.

*Proof.* In a Hamilton path record the three singleton vertices in order and compress each nonempty run through one block to its block name. There are four gaps among the singletons including both ends. Inside a gap the word is empty, a single block name, or both block names in the unique admissible order. A block cannot recur inside a gap because all inter-block arcs have one orientation. For a legal word with $i$ runs of $A$ and $j$ of $B$, the expansion has exactly $P_i(A)P_j(B)$ possibilities. Every Hamilton path has exactly one such description. The finite coefficients from the six orders and $4^4$ gap words per order are below. This proves the identities by column subtraction. The accompanying script enumerates the words directly from the six arc bits.

| $(i,j)$ | mask 12 | mask 28 | mask 13 | mask 29 |
|---|---:|---:|---:|---:|
| 1,1 | 9 | 9 | 13 | 15 |
| 1,2 | 5 | 4 | 12 | 11 |
| 2,1 | 3 | 4 | 10 | 11 |
| 2,2 | 2 | 2 | 13 | 13 |
| 1,3 and 3,1, each | 0 | 0 | 2 | 2 |
| 2,3 and 3,2, each | 0 | 0 | 4 | 4 |
| 3,3 | 0 | 0 | 2 | 2 |

All omitted coefficients vanish. Writing $S(A)=P_2(A)+2H(A)$ gives the same determinant $D=S(A)H(B)-H(A)S(B)$. The quantity $S$ counts two ordered paths allowing either to be empty. Both $S$ and $H$ multiply under an ordered tournament join. Indeed each color path is the concatenation of its parts in the two joined blocks. This permits a search for coprime receivers using only multiplicative coordinates to test the gain. A third path-cover coordinate can still affect the upper midpoint.

## Exact transitive flank classification

**PROVED.** Take $A,B$ transitive with lengths $a,b\ge1$, and set $X=2^a,\ Y=2^b$. A transitive tournament of size $k$ admits one ordered one-path cover, $2^k-2$ ordered two-path covers, and $3^k-3\cdot2^k+3$ ordered three-path covers. Each path is determined by its vertex set, so these numbers count surjections onto the colors. Substitution gives
$$
 h_{12}=2XY-X+Y+1,\qquad h_{28}=2XY+1,
$$
with upper gain $h_{29}-h_{13}=2+X-Y$. On the lower edge an absolute gain of two requires $\{a,b\}=\{1,2\}$ by factoring the difference of powers of two. The crossings are $15,17$ and $19,17$. Their midpoints are 16 and 18. On the upper edge an absolute gain of two requires $a=b$ or $(a,b)=(2,3)$. The latter gives $321,319$.

For $a=b=k$, the lower two heights are $2\cdot4^k+1$, and the upper heights are $M_k-1,M_k+1$ with
$$
 M_k=2\cdot9^k-4\cdot6^k+7\cdot4^k-6\cdot2^k+4.
$$
This family gives an unbounded sequence of exact one-arc flips. Every $M_k$ is 2 modulo 3, as is 320, whereas $E_{61}=2^{60}(2^{61}-1)$ is 1 modulo 3. The only midpoint 1 modulo 3 from these two edges with arbitrary transitive flanks is 16. Allowing nontransitive blocks gives the stronger obstruction below.

## The lower arc cannot cross the exponent-61 target, even with unrestricted receivers

**PROVED.** For arbitrary nonempty $A,B$, the two lower-edge heights are the real coordinate and the real coordinate minus the coefficient of $\sqrt{-2}$ in
\[
 (H(A)+S(A)\sqrt{-2})(H(B)-S(B)\sqrt{-2})=h_{28}+D\sqrt{-2}.
\]
Indeed the mask-28 column gives $h_{28}=H(A)H(B)+2S(A)S(B)$. An exact crossing with signed gain $D=2e$, $e=\pm1$, has midpoint $E=h_{28}-e$.

For every tournament $T$ of order $n\ge2$, $4$ divides $S(T)$. Pair each subset with its complement in the definition of the ordered two-cover count. Each product of the two induced Hamilton counts is odd, including the empty-path convention. There are $2^{n-1}$ unordered complementary pairs, an even number. Thus $|D|=2$ forces a singleton receiver. Its pair $(H,S)$ is $(1,2)$. For either location of that singleton, $|D|=P_2(T)$ for the other receiver $T$. If $|T|=n$, each nonempty proper subset can serve as the first color class and its complement as the second. Both induced tournaments have a Hamilton path. Thus $P_2(T)\ge2^n-2$ for $n\ge1$. A singleton has $P_2=0$ and the unique two-vertex tournament has $P_2=2$. **Exactly the two flank orders $(1,2)$ and $(2,1)$ give a unit crossing. The complete lower midpoint set for arbitrary receivers is $\{16,18\}$.**

The norm identity also explains a residue obstruction directly, before using the last size bound.

* If $A$ is the singleton and $h=H(B)$, then $S(B)=2h-2e$. Hence $E=9h-9e$.
* If $B$ is the singleton and $h=H(A)$, then $S(A)=2h+2e$. Hence $E=9h+7e$.

Every attainable midpoint on this lower edge is consequently $0,2,$ or $7$ modulo 9. For every odd exponent $p\ge3$, set $z=2^{p-1}\equiv1\bmod3$. Then $E_p=z(2z-1)$ satisfies $E_p-1=(z-1)(2z+1)\equiv0\bmod9$. **This excludes the lower edge at every odd Mersenne exponent, including 61, for all receiver sizes and all internal orientations.**

## Necessary conditions on the unrestricted upper edge

**PROVED.** Write $a=H(A),s=S(A),u=S_3(A)$ and $b=H(B),t=S(B),v=S_3(B)$, where $S_3$ counts three ordered paths allowing empty slots. Converting nonempty runs to occupied slots gives
\[
 h_{13}=3ab-2at-4sb+7st-2sv-2ut+2uv,\qquad
 h_{29}-h_{13}=sb-at+2ab.
\]
If exactly one receiver is a singleton, the signed gain is divisible by four. Indeed it is $4b-t$ if $A$ is the singleton, and $s$ if $B$ is the singleton. Two singletons give midpoint 14. A crossing at $E_{61}$ therefore needs two receivers of order at least two.

*Modulo four.* In this case $s,t$ are multiples of four, and $a,b,u,v$ are odd. For $u,v$, parity follows by summing odd products over all $3^n$ color assignments. Thus $h_{13}\equiv ab\bmod4$. Suppose the upper gain is $2e$, $e=\pm1$, and $E=h_{13}+e=0\bmod4$. Then $ab\equiv-e\bmod4$, while $e=ab+(s/2)b-a(t/2)$. These identities force exactly one of $s,t$ to equal 4 modulo 8. At order two the two-cover count is four. At order $n\ge3$, the odd-cycle packing formula gives $S(T)=\sum_\pi 4^{c(\pi)}2^{u(\pi)}$ over sets of disjoint directed odd cycles, where $u(\pi)$ counts uncovered vertices. Terms contributing 4 modulo 8 have precisely one cycle covering the entire tournament. Therefore one of the two receivers must have order two or odd order with an odd number of directed Hamilton cycles. [THM-5269, slot cover and odd-cycle packing](../../../01-canon/theorems/THM-5269-the-q-slot-cover-count-is-the-odd-cycle-packing-polynomial-at-2q-q-frozen-two-cover-fibres-delayed-choices-in-a-lattice-and-flexible-cores-under-the-one-port-alphabet.md)

*Modulo three.* The slot-cover polynomial $S_q(T)$ has exponents of the same parity as $n=|T|$, since replacing an odd cycle by one packing component changes the number of components by an even integer. Thus $S_2(T)\equiv(-1)^n H(T)\bmod3$, while $S_3(T)\equiv0\bmod3$ for every nonempty $T$. Put $\alpha=(-1)^{|A|},\beta=(-1)^{|B|}$. The upper gain yields $2e\equiv(2+\alpha-\beta)ab$. Also $h_{13}\equiv st-(sb-at)$, so $E\equiv(\alpha\beta-1)ab-e\bmod3$. In particular a midpoint 1 modulo 3 has exactly the following possibilities under these two equations.

| Upper gain | Order parities $({\rm ord}(A),{\rm ord}(B))$ | $H(A)H(B)\bmod3$ |
|---|---|---:|
| $+2$ | even, odd | 2 |
| $-2$ | both even or both odd | 2 |

For $E_{61}$ both the modulo-four and modulo-three conditions apply. The upper edge with unrestricted receivers remains open.

## Each ordered pair of receiver cores needs at most six padding tests

**PROVED.** Strip all singleton strong components from a receiver. The remaining induced tournament is its core. For a purely transitive receiver, keep one singleton as a nonempty base. Each original receiver is an ordered join of its strong components. Inserting $i$ singleton components at arbitrary positions multiplies its $S_q$ by $q^i$, since each singleton can enter any one of the $q$ color paths. Its height stays fixed.

For base profiles $(a,s,u)$ and $(b,t,v)$ as above, the padded upper gain is $2e$ exactly when
\[
 2^i L-2^j R=K,\qquad L=sb,\quad R=ta,\quad K=2(e-ab).
\]
If $ab=1$, both receivers are transitive and the complete formula above applies. Otherwise $K\ne0$ and there are at most three candidate pairs $(i,j)$ for each sign. If the two summands have unequal 2-adic valuations, the smaller valuation equals $\nu_2(K)$. Choosing its side fixes the padding on that side, and one integer division gives the only possible padding on the other. If the valuations coincide at $d$, write $L_{\rm odd},R_{\rm odd}$ for their odd parts. Then $2^d(L_{\rm odd}-R_{\rm odd})=K$, with at most one possible $d$. A candidate is retained exactly when both exponents are nonnegative integers. Every surviving candidate also has an explicit midpoint from $h_{13}$ by substituting $(s,u,t,v)\mapsto(2^is,3^iu,2^jt,3^jv)$.

**FINITE-EXACT.** Through core order eight, the 6,420 singleton-free ordinary classes give 1,730 distinct triples including the extra singleton base. Among all ordered pairs with at least one nontransitive receiver and unbounded padding there are 75 solutions counted by profiles, sign and padding. They realize 75 distinct midpoints. The largest is 1,113,815,520,793,306. Hence an upper crossing at $E_{61}$ requires a receiver with at least nine vertices left after all singleton strong components are stripped. The matched transitive infinite family is separately excluded by its residue modulo three. The checker recognizes singleton-free cores by testing whether each vertex belongs to a directed triangle. Indeed, if a vertex lies on none, every in-neighbor beats every out-neighbor, so that vertex is a singleton strong component. For order eight the checker uses the [Session 67 ordinary class ledger](../session67_metagraph_enumeration_information_20261026/session67-root/output/nodes_8.tsv). Slot counts are evaluated by summing induced Hamilton counts over two and three colors. [Unbounded-padding search](ten_padded.py)

**PROVED with a finite boundary check.** At $E_{61}$ the total receiver order is at most **75**. To see this, every coefficient in the mask-13 column is at least $2/3$ of the corresponding coefficient of $S_3(A)S_3(B)$, by $S_3=P_3+3P_2+3H$. Therefore
\[
 h_{13}\ \ge\ \tfrac23 S_3(A)S_3(B)\ \ge\ \tfrac23\,3^{|A|+|B|}.
\]
Every color assignment contributes at least one path cover. This excludes total order at least 77. For total 76 use the exact transitive lower bound $L(a,b)$ at each ordered pair of sizes, evaluating mask 13 at $H=1,S=2^n,S_3=3^n$. Each nonempty path-cover count in a tournament is at least its transitive value, by the same surjection argument. The only pairs with $L(a,b)\le E_{61}+1$ are $(2,74),(3,73),(73,3),(74,2)$. A size-three receiver here must be transitive since $3\nmid H(A)H(B)$.

A nontransitive tournament with just one directed triangle has height three. Indeed every outside vertex dominates or is dominated by the entire triangle, as a mixed attachment forms a second triangle. The remaining vertices form a transitive order, and vertices dominating the triangle all dominate the vertices below it, again by uniqueness. Hence the whole tournament is an ordered join of singletons and that triangle. It follows that the long receiver in each of the four pairs is transitive or has at least two directed triangles. In the latter case mark one of those two triangles. In $P_j$ count surjective color assignments to the components of each odd-cycle packing, weighted by $2^{\#\text{cycles}}$. For the long receiver of size $n$, the empty packing and two single-triangle packings give at least $P_j({\rm TT}_n)+4 P_j({\rm TT}_{n-2})$. Substitution into the positive mask-13 column improves $L(a,b)$ by $4L(a-2,b)$ or $4L(a,b-2)$ on the long side. All four improved lower bounds exceed $E_{61}+1$. For two transitive receivers the complete classification above already excludes the target. The upper search therefore only needs total receiver order at most 75.

**Reproduction.** From the repository root run `python3 -B 05-knowledge/results/torsion_24_prime_graphs_20261129/ten_fibres.py`. It reads the 64-board atlas, enumerates the lift table, checks the two-bit decoder on every central lift, calculates the two-block coefficients, and tests the modular conditions. Run `python3 -B 05-knowledge/results/torsion_24_prime_graphs_20261129/ten_padded.py` for the core search with arbitrary singleton padding. [Lift and coefficient checker](ten_fibres.py) · [Padded core checker](ten_padded.py)
