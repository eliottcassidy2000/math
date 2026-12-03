# Two calibrated Fermat switches and their entropy decoders

**FINITE-EXACT.** On 16 vertices the ordinary Hamiltonian count can pass from 65,537 to 65,539 by reversing one arc, and from 458,759 to 458,761 by reversing one arc. The respective numbers of cyclic triples are 26 and 36 at both ends. All four cores are strong. On enlarged boards, three additional disjoint arc reversals synchronize the five-positive-row tetrahedral step. The starting and ending identities are $H=2S+1$, with $S$ the sum of the five marked scores. The computation and all orientation bits are in [lift_check.py](lift_check.py).

| Ordinary count | Core order, host order | Five indices before | Five indices after | Tetrahedral total |
|---|---|---|---|---|
| 65,537 → 65,539 | 16, 51 | 10,22,27,32,51 | 11,21,26,33,51 | 32,768 → 32,769 |
| 458,759 → 458,761 | 16, 91 | 45,54,61,73,80 | 45,53,62,74,79 | 229,379 → 229,380 |

Each index is one plus the outdegree, and contributes $F(j)=(j^3-j)/6$. In the first row place the 16-core **after** a transitive 35-vertex prefix. The active core arc is $9\to8$, giving index 10 → 11 at vertex 8. A prefix site at rank $j$ has label $j-1$. Reverse the three adjacent comparisons on label pairs $(21,20),(26,25),(32,31)$. The five labels are $8,21,26,31,50$. In the second row append a 75-vertex transitive suffix. The active core arc is $8\to12$, giving index 80 → 79 at vertex 8. A suffix site at rank $j$ has label $15+j$. Reverse the adjacent comparisons $(69,68),(77,76),(89,88)$. The five labels are $60,69,76,88,8$.

In both constructions the four arcs are vertex-disjoint and initially point in the indicated order. All sixteen subsets of the four switches give genuine labelled tournaments. The ordinal chains have one Hamiltonian path in every state, so the ordinary count of the whole board is its core count. Each arc exchanges adjacent endpoint degrees, which keeps the triangle count constant. Each extreme of each marked diagram uses exactly five positive summands.

The inherited 16-core sevenfold move had a different start board and different rooted data. On its two fixed extreme boards no single core flip supplies gain two. The previous 233 and 1,631 moves used two directed paths of length two to change their marked scores. The present switches use four disjoint arcs and couple both changes through the core arc's marked endpoint. [Earlier four-flip witnesses and the old Fermat core](../prescribed_start_primegame_f1_20261203/README.md)

## Rooted joins and the portable product

Let $A\Rightarrow B$ denote the ordinal sum with the one cross arc $a\to b$ reversed. For rooted $A$ let $h_A$ be its Hamiltonian path count, $e_A$ the count of those paths ending at $a$, and $R_A=\sum_{X\not\ni a} H(A[X])s_a(A-X)$, where $s_a$ counts paths starting at $a$ and $H(\emptyset)=1$. Write the right rooted profile in the *dual* orientation. Splitting any spanning path at its possible return $b\to a$ gives
\[
 H(A\Rightarrow B)=h_Ah_{B^{op}}+R_AR_{B^{op}}-e_Ae_{B^{op}} .
\]
[THM-4866, one-arc join law, §B](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

The discovery search put one rooted eight-site tournament on each side of this join. It matched the prescribed height before and after editing the right component and identified arc changes after aligning the right root. The prime row below is conversed *after* forming the join to put the active site at the required index without a suffix. The checker evaluates these three-integer profiles and independently counts all Hamiltonian paths by subset DP on the 16 vertices.

| Target before | Left $(h,R,e)$ | Right dual before | Right dual after |
|---|---|---|---|
| 65,537 | (79,133,19) | (173,391,7) | (161,398,6) |
| 458,759 | (53,467,1) | (657,908,98) | (657,908,96) |

**PROVED from the eight-site certificate.** Hold fixed the second row's right component, its root and the one editable arc. For *every* left rooted tournament, reversal increases the ordinary count by exactly $2e_A$. In the reverse direction it subtracts that product. The right component's paired-root coordinates differ only at its marked endpoint, so all the other terms cancel. At gain two, the starting count is $657h_A+908R_A-98$.

This gives infinitely many genuine single-arc unit rungs in the odd-count normalization. For $m\ge3$, take a transitive $m$-chain with its extreme arc reversed and root it at its initially first site. It has $h=2^{m-2}+1$, the usual one-upset formula. For a direct count, the unique path avoiding the reversed arc follows the original order; paths using the reversed arc allocate every middle site to its left or right, with increasing order on both segments. Only the originally last site can precede the root, so $e=1$. The complement of a root-containing subset is transitive. Each root-containing subset has one path starting there except the pair consisting of the root and the originally last vertex. Thus $R=2^{m-1}-1$. Substitution gives the infinite sequence of actual rungs
\[
 (2473\cdot 2^{m-2}-349)\quad\longrightarrow\quad(2473\cdot 2^{m-2}-347).
\]
This fixed right gate cannot give 65,537 at gain two for any left order. The required equality $657h_A+908R_A=65635$ gives $h_A\equiv831\pmod {908}$ but $h_A\le99$. For the other row the gain is the different linear functional $-12h_A+7R_A+e_A$. A universal prime-and-septuple theorem would require existence of the appropriate rooted triples, or other gates.

## Two queries for all sixteen states

For each cut $S$, use the sums of the two directed cut ranks over $\mathbf F_2$. Order the four switch bits $(a,b,c,d)$ as the core arc first and the three chain arcs in their listed order. These empirically discovered equations are certified on every subset:

| Host | Whole-host cut labels | Entropy |
|---|---|---|
| 51 | 2,3,7,8,13,19,20,23,26,27,30,32 | $19+a+2b+2c-2d$ |
| 51 | 8,14,15,21,22,25,27,31 | $14+2b-2c$ |
| 91 | 6,7,10,11,12,15,67,68,77,78,88,90 | $18+a+2b+2c-2d$ |
| 91 | 14,69,77,78,87,88 | $8+2c+2d$ |

**FINITE-EXACT.** In each pair the 16 possible readings are all different. Thus the two measurements of an unknown member of the specified four-arc family recover the pending individual flips for either prescribed endpoint. Their optimality has a short proof. Reversing one directed arc changes each directed cut rank by at most one, so any cut entropy changes by at most two. On a four-bit cube its integral range has diameter at most eight. A single cut has at most nine possible readings. More generally $q$ cuts identifying all states of an independent $k$-arc family must satisfy $(2k+1)^q\ge 2^k$, including adaptive queries by the corresponding decision-tree bound.

**FINITE-EXACT, different prediction task.** Consider the unedited board and **every** single-arc neighbor obtained by editing anywhere on its full host. There are 1,275 such neighbors at order 51 and 4,095 at order 91. The *same two four-site queries* on absolute labels $\{8,10,13,14\}$ and $\{8,10,12,15\}$ isolate the prescribed neighbor at each start. On the 51-site host the original pair $(6,8)$ becomes $(8,6)$ at that unique neighbor. On the 91-site host $(8,6)$ becomes $(6,6)$. This test includes the full exterior chains in the complementary side of each cut. An unknown state promised to lie in one of the two different experiments needs a specification of its host.

Run the checker with Python 3. It uses the prior session's subset DP and binary rank routine, and checks all claimed corners and all 5,370 possible single-arc edits across the two starting hosts.
