# One physical flip for two marked prime-cycle clocks

**PROVED.** There are two tournaments on the same 19 vertices differing in one arc, a fixed acceptance rule on primitive directed cycles, and a common automorphism of order seven. At every length $n+4$, $n\ge1$, the negative board has $W_n=n2^n-1$ accepted cycles in one phase and $7W_n$ in total. The positive board has $C_n=n2^n+1$ in one phase and $7C_n$ in total. The order-seven action is free on the accepted cycles. These are Cullen and Woodall **numbers**. The construction requires no primality hypothesis. [Luca and Shparlinski, definitions](https://www.impan.pl/en/publishing-house/journals-and-series/colloquium-mathematicum/all/107/1/87944/pseudoprime-cullen-and-woodall-numbers)

## The tournaments and the mark

Take vertices in the order $z,a,b,x,y,L_0,\ldots,L_6,R_0,\ldots,R_6$. Within each seven-vertex block orient by forward differences $1,2,3\pmod7$. Across blocks and among the first five vertices orient all arcs forward in the displayed order, except that every $R_i\to z$. For the negative board also reverse $x\to y$. Thus translation on both seven-vertex blocks, fixing the other five vertices, is a common automorphism. All additional choices below label an observable on this tournament.

Count cyclic words modulo rotation, with the start uniquely specified by their single occurrence of $z$. Admit precisely words of the following form.

* After $z$ take one of two prefixes, $a,b$ or $x,y$, then enter $L_t$. This fixes the phase $t$.
* From $L_t$ take exactly $n$ arcs to $R_t$ or $R_{t+1}$, staying in the union of the two blocks. Permit only steps $+1,+2$ within each block. Finish at $z$.
* Call a middle walk distinguished when its first arc is the crossing into $R$ and every remaining step is $+1$. With prefix $a,b$, accept all permitted walks except the distinguished one ending at $R_t$. With prefix $x,y$, accept exactly the distinguished walks to the two permitted endpoints.

These are length $n+4$ cycles since the middle is preceded by three arcs and followed by one. Each is non-backtracking since it lies in a tournament. Its single visit to $z$ rules out a proper power. Repetitions of other vertices are allowed. For $n\ge16$ the length exceeds the number of vertices, so every admitted word repeats some vertex and cannot be a simple odd cycle in the Hamiltonian packing formula.

Fix $t$, the terminal vertex $R_j$, and the crossing time $i\in\{1,\ldots,n\}$. There are $2^{i-1}$ possible walks from $L_t$ before the crossing and $2^{n-i}$ possible backwards reconstructions from $R_j$ after it. The crossing arc joins any two resulting endpoints. Thus exactly $n2^{n-1}$ walks land at each terminal. Exactly one is distinguished, since its crossing must land at $R_{j-n+1}$. The permanent prefix supplies $2n2^{n-1}-1$. Reversing the physical gate to $x\to y$ enables exactly two additional cycles per phase. Translation sends phase $t$ to $t+1$, acts freely, and commutes with the flip. At $n=3$ the phase counts are 23 and 25 and the totals are 161 and 175.

This construction uses a fixed marked language, including the allowed two steps and the two prefixes. The unmarked Ihara zeta counts other primitive cycles as well. The unique visit to the mark removes the need for Möbius inversion in this sector. Before closing with $z$, the weighted adjacency of the two marked blocks has constant outdegree two on each block's internal steps. Its off-diagonal walk count records the possible time of crossing. The ordinary trace of the unclosed block-upper-triangular matrix discards this entire term.

## Three transfer coordinates

**PROVED.** Over the rationals the minimum dimension of a constant linear representation $s_n=uM^nv$ for either full sequence $s_n=n2^n+\epsilon$, $\epsilon\in\{-1,1\}$, is three. A $2\times2$ Jordan block with diagonal 2 and superdiagonal 2 has upper-right power entry $n2^n$. Adjoin a fixed coordinate of eigenvalue 1 and read it with sign $\epsilon$. The minimal shift polynomial is $(X-2)^2(X-1)$ because the factor $n$ requires a repeated root at 2 and the nonzero constant requires a root at 1. Equivalently, the three-by-three Hankel determinant with top-left term $s_m$ is $-4^{m+1}\epsilon$, nonzero for any $m\ge0$. Thus the same three coordinates suffice for both signed counts and their sevenfolds. This rank is the linear recurrence rank. Mordell–Weil rank refers instead to independent infinite-order points on an elliptic curve. [Earlier Cullen–Woodall elliptic torsion and twist construction](../cullen_woodall_keller_torsion_rank_20261130/README.md)

## Ordinary Hamiltonian counts on fourteen index families

**PROVED from inherited path-cover identities and finite-exact literal witnesses.** First, if $n\ge3$ has odd part in ${1,3,5,7,13}$, all four numbers $W_n,C_n,7W_n,7C_n$ are ordinary Hamiltonian counts of tournaments. For $n=d2^r$, substitute $k=n+r$ into the signed rails $d2^k\pm1$. The previous paired selector covers the dyadic case and the positive cases with these coefficients. The prior three-coefficient pair also gives the negative branch at $d=3$. The following table collects explicit two-sided evidence for the other negative branches and gives a uniform treatment of the low exponents. Some of the individual components already appear elsewhere. [Six signed-height selectors](../chanpak_six_signed_height_pairs_20261118/README.md) · [Prior negative pair with slopes 96 and 672](../chanpak_moonshine_prime_blocks_20261118/README.md) · [Prior 49-slope negative reader](../chanpak_target_passports_20261117/CONTACT_PASSPORT.md)

For each row use a fixed core $D$, mask $I$, a transitive block of width $w\ge1$, and a terminal. The terminal beats the block, the block beats $D$, and exactly the vertices in $I$ beat the terminal. Let $G$ count ordered covers of $D$ by paths $P,S$, with $P$ nonempty ending in $I$ and $S$ possibly empty. Let $Q$ further require $S$ empty or its first vertex outside $I$. The one- and two-run decomposition of the transitive block gives $H=G2^w+H(D)+Q-G$. The checker stores the literal outgoing rows and mask for each cell, recomputes $G,Q,H(D)$, and directly computes the full height at widths 1, 2, 3. Each lower intercept is $-1$, and each upper intercept is $-7$.

| Odd coefficient $d$ | Lower slope $G$ | Upper slope $G$ | Upper width for $7(d2^k-1)$ |
|---:|---:|---:|---:|
| 3 | 3 | 672 | $k-5$ |
| 5 | 5 | 560 | $k-4$ |
| 7 | 224 | 49 | $k$ |
| 13 | 26 | 91 | $k$ |

When the width specified by slope and target is zero or negative, the checker reads the target from the order-nine witness table and counts its paths independently. This covers every negative case $k\ge1$, beyond the clock indices. The positive cases inherit exactly the exclusions for lower values 7 and 21; neither occurs in the five clock index families with $n\ge3$. [Explicit small tournament bank](../chanpak_birth_atlas_metagraph_20261117/metagraph/witnesses.tsv)

**PROVED.** The same four ordinary counts are attained whenever the odd part of the clock index is in the additional set $\{15,47,75,81,115,123,141,181,249\}$. For each such $d$ the certificate supplies four cores of order at most nine, with intercept $b$ running through $-7,-1,1,7$. Each slope is $|b|d2^j$ with $j<d$. For $n=d2^r$, take width $w=n+r-j$, always positive. This gives exactly $|b|n2^n+b$. Each core has its outgoing vertices and marked set specified explicitly, and its two path-cover integers can be checked without constructing the large graph. [All 36 core rows](prime_cores.txt)

In particular **actual primes** $p$ and their ordinary sevenfolds occur for the Cullen index 141 and the Woodall indices $3,6,30,75,81,115,123,249,362,384$. For $C_{141}=141\cdot2^{141}+1$, the two positive cores have slopes 4512 and 1974, so the boards have orders 146 and 149. For $W_{384}=3\cdot2^{391}-1$, the negative cores of slopes 3 and 672 give orders 397 and 395. These are construction orders. Up to height $X$, the fourteen index families contribute $O(\log\log X)$ distinct clock values since $n=d2^r$ must be $O(\log X)$. Thus even uniform realization of all four heights on these rays leaves the arbitrary-prime selector open. The primality checks below make these examples verifiable without consulting a prime list.

* For $P=C_{141}$, direct modular powering gives $5^{(P-1)/2}=-1\pmod P$. For any prime divisor $q$ the order of 5 modulo $q$ therefore contains the full $2^{141}$ factor of $P-1$. Hence $q\ge2^{141}+1>\sqrt P$ and $P$ is prime.
* For each listed $P=W_n$, the checker gives integers $D,a$ with $2D(a^2-D)$ coprime to $P$. In the quadratic algebra modulo $P$ take the norm-one element $u=(a+\sqrt D)/(a-\sqrt D)$. Exact powering yields $u^{(P+1)/2}=-1$. For any prime divisor $q$ of $P$, the order of $u$ modulo $q$ carries the full power of two $s$ dividing $P+1$. In the split algebra the norm-one group has order $q-1$, and in the nonsplit quadratic field it has order $q+1$. Thus $q\ge s-1>\sqrt P$, the last inequality being checked at each index. For $n=384$ take $D=-3$, $a=6$ and $s=2^{391}$. This is the earlier termwise torus certificate applied to explicit ordinary tournament heights. [Earlier Cullen–Woodall prime certificate](../cullen_woodall_pollock_orbit_exact_20261129/README.md)

**FINITE-EXACT.** For $n=3,4,5,6$, respectively, a single ordinary tournament flip changes $7W_n\to7C_n$ at the following vertices. Labels are zero-based and mask bit $j$ in row $i$ means $i\to j$. These directly check the upper switch at specified indices. General existence of one such switch on these infinite families remains open here.

| $n$ | Heights | Flipped pair | Outgoing rows before flip |
|---:|---:|---|---|
| 3 | $161\to175$ | 3, 5 | 218, 252, 185, 176, 224, 65, 140, 32 |
| 4 | $441\to455$ | 0, 2 | 158, 236, 120, 48, 226, 193, 137, 12 |
| 5 | $1113\to1127$ | 6, 7 | 446, 380, 376, 208, 224, 456, 385, 262, 24 |
| 6 | $2681\to2695$ | 0, 2 | 1008, 861, 985, 465, 736, 974, 640, 258, 592, 136 |

The two observables part ways even at a prime. At $n=2$, the marked count is $W_2=7$, a forbidden ordinary Hamiltonian count. At $n=3$, ordinary height 161 is attained, but no board of that height admits an order-seven automorphism. Indeed such an automorphism would act nontrivially on a strong component whose Hamiltonian height divides 161. An order-seven symmetric strong component has height 175, 189 or at least 2163. A Hamiltonian construction valid at this prime must therefore discard the sevenfold *vertex* symmetry, even though both target numbers can survive. The previous optimal $735\to763$ lift separately shows the same distinction between preserving a numerical pair and preserving its old labelled odd-cycle witness. [THM-1370, universal holes 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [THM-5099, sevenfold symmetry gap](../../../01-canon/theorems/THM-5099-value-refined-scc-recurrence-and-sharp-seven-symmetry-gap.md) · [Marked 735 to 763 lift](../h23_sevenfold_flip_return_20261130/LIFT.md) · [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

Run `python3 marked_clock.py` in this directory. It traverses every admitted middle word at lengths 1 through 8 in all seven phases of both boards, verifies the two orientations and translation, and checks the ordinary examples by vertex-subset dynamic programming.


### A finite limit for a single internal flip

**FINITE-EXACT.** In the one-exit construction above, take every unlabelled core $D$ of order at most nine, every subset of marks, and every single arc reversal internal to $D$. Restrict to negative intercept $-7$ and positive slopes whose quotient by seven has odd part in $\{1,3,5,7,13,17\}$. No reversal keeps the slope and changes the intercept to $+7$. The counts below use all masks on each representative before any symmetry reduction. They concern this specific type of reversal.

| Core order | Isomorphism classes | Admissible marked cores | Slope-preserving reversals | Also change the offset | End at $+7$ |
|---:|---:|---:|---:|---:|---:|
| 2–5 | 19 | 0 | 0 | 0 | 0 |
| 6 | 56 | 3 | 0 | 0 | 0 |
| 7 | 456 | 8 | 0 | 0 | 0 |
| 8 | 6,880 | 23 | 9 | 2 | 0 |
| 9 | 191,536 | 68 | 36 | 5 | 0 |

An empty or one-site core has no internal arc to flip. The positive controls are the ordinary negative and positive wrapper certificates above, the 45 slope-preserving reversals, and the seven among them that do change the offset. The subset-DP census computes full-path starts and ends independently and joins complementary subsets to form the two-cover statistics. Reproduce it with nauty's default upper-triangular output.

```sh
c++ -O3 -std=c++17 upper_core_flips.cpp -o /tmp/upper-core-flips
for n in 2 3 4 5 6 7 8 9; do
  gentourng -q "$n" | /tmp/upper-core-flips "$n"
done
```
