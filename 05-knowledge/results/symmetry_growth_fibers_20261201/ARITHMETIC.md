# Which local Fibonacci clocks can be reversed independently?

**PROVED.** For each $r$ there are $r$ independent local Fibonacci clocks with the following property. For any partition of these clocks, one can adjoin primes to their squarefree modulus so that exactly the clocks in each block must reverse together. The total period stays fixed. The minimum number of added primes equals the number of blocks of size at least two. In particular, a single extra prime can cut the isometry group by $2^{r-1}$ on exactly the same number of states.

## From local distances to an isometry group

Take a nonempty finite list of periods $m_i\ge 3$, put $M=\operatorname{lcm}_i m_i$, and identify the joint orbit with $X=\mathbb Z/M$. On $X$ retain the labelled pseudometrics
$$
 d_i(s,t)=\min((s-t)\bmod m_i,(t-s)\bmod m_i).
$$
These measure shortest-path distance in each local undirected cycle. An isometry is a permutation of $X$ preserving every $d_i$ for every pair. Join distinct indices $i,j$ when $\gcd(m_i,m_j)>2$. Write $c$ for the number of connected components.

**PROVED (clock isometries).** All isometries are $t\mapsto b+ut\pmod M$, where $b\in X$ and $u\bmod m_i\in\{1,-1\}$ for all $i$. The origin stabilizer is $C_2^c$. The full group has order $M2^c$.

Indeed $d_i(s,t)=0$ recovers equality modulo $m_i$, so an isometry induces an isometry on each entire quotient cycle. Once the image of zero and of its neighbor one are specified, all vertices of a cycle are forced in order. Subtract the common image of zero. The local maps now have the form $t\mapsto\epsilon_i t$ with $\epsilon_i=\pm1$. The image of one must solve $u\equiv\epsilon_i\pmod{m_i}$ simultaneously. The generalized Chinese remainder theorem gives a unique solution modulo $M$ exactly when signs agree modulo each pairwise gcd. Opposite signs differ by two, so this is precisely constancy on connected components. Every solution is a unit whose square is one and gives the claimed isometry. Each period is at least three, hence opposite signs act differently.

Adjoining one clock that touches $k$ old components changes $c$ to $c+1-k$, including $k=0$. If its period divides $M$, some old period shares an odd prime factor or a factor four with it, so $k\ge1$. In this case dropping that clock is a bijection of states and preserves the old distances. It forgets precisely the additional equalities of orientation on those $k$ components. If the designated *forward* time step itself is preserved, an isometry commuting with that step is just a translation, since its value at zero determines it everywhere.

For the arithmetic specialization choose distinct odd primes $p_i$, let $Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$, and take the full local orbit $\{Q^t\bmod p_i\}$ in each coordinate. Then $m_i=\pi(p_i)=\operatorname{ord}_{p_i}Q$ is its Pisano period. The first return of the Fibonacci pair $(F_t,F_{t+1})$ to $(0,1)$ gives the same period by the matrix power formula. CRT identifies the joint orbit with the powers of $Q$ modulo the product. The labels remember which prime gave each metric. An extra prime at unchanged $M$ supplies an extra metric on the same set.

The earlier full, projective, signed and trace clocks show that different measurements of the same Fibonacci matrix recover different periods. The mixed-sign scalar $Q^{150}=49I\bmod100$ already exhibits a failure of inferring a global sign from local signs. The half-period action at modulus 30 acts differently on its prime factors. The question here retains each full local cycle and varies the time-reversal symmetry of their joint state. The whole investigation uses squarefree moduli, avoiding a lift-delay assumption at Wall–Sun–Sun primes. [Earlier clock comparison](../session111_scale_connections_20261030/PISANO_GROUPS.md) · [Filtered half-period at 30](../pisano_5_15_25_decimal_half_turn_20261202/README.md) · [Recorded lift-delay correction](../session109_pisano_symmetry_20261030/history/PISANO_LIFT_CORRECTION.md) · [THM-4656, golden orbit explosion](../../../01-canon/theorems/THM-4656-wall-sun-sun-golden-orbit-explosion.md)

## Building primes with prescribed periods

Here is an elementary supply sufficient for both constructions. For each odd squarefree $n\ge19$ coprime to $3$ with $\sum_{q\mid n,\ q\text{ prime}}1/q\le1/2$, there is an odd prime $p$ with $\pi(p)=2n$.

Write $L_j=\operatorname{tr}(Q^j)$ for the Lucas numbers. Their parity pattern from $L_0=2,L_1=1$ makes $L_n$ odd. If $p\mid L_n$, Cayley–Hamilton and $\det Q^n=-1$ imply $Q^{2n}=I\bmod p$. Its exact period is $2d$ for some $d\mid n$, since its determinant has order two. If $d<n$, take a prime $q\mid n/d$ and write $h=n/q$. Then $Q^h$ is an involution of determinant $-1$ over the odd field. Its eigenvalues are $1,-1$, so $p\mid L_h$.

For odd $h,q$ with $q$ prime the trace identity gives $L_{qh}=P_q(L_h)$, where $P_0=2,P_1=x,P_j=xP_{j-1}+P_{j-2}$, using $\det Q^h=-1$. The coefficient of $x$ in $P_q$ is $q$, and all other terms have odd degree at least three. Indeed $P_{2k}(0)=2$ and the linear coefficient increases by two with each odd index. Thus $P_q(x)/x\equiv q\pmod{x^2}$. For $p\mid L_h$ this yields $v_p(L_n)=v_p(L_h)+v_p(q)$. If every $p\mid L_n$ had smaller period, assignment of one such $q$ to each $p$ would give
$$
 L_n\ \bigm|\ n\prod_{q\mid n,\ q\text{ prime}} L_{n/q}.
$$
But for odd $j$, $L_j=\varphi^j-\varphi^{-j}$, with $\varphi=(1+\sqrt5)/2$. The right side is less than $n\varphi^{n/2}<\varphi^n-1<L_n$. The middle inequality holds at $n=19$, and $\varphi^{n/2}/n$ increases thereafter with $\varphi^{n/2}/n>2$. The contradiction proves the supply lemma.

The primitive-divisor theorem for Lucas sequences gives a wider route. For odd $n\ge17$, a primitive divisor of $F_{2n}=F_nL_n$ has first zero index $2n$, hence divides $L_n$. The same matrix identity forces its full period to be exactly $2n$. For Fibonacci numbers the hypotheses hold since the characteristic roots have sum one, product $-1$ and ratio of absolute value greater than one. The elementary supply above suffices for all results here. [Bilu, Hanrot and Voutier, Theorem 1.4](https://hal.inria.fr/inria-00072867) · [Wall on Fibonacci periods](https://doi.org/10.1080/00029890.1960.11989541)

## Universality and the exact price of imposing a partition

**PROVED (realization).** Every finite simple graph is an induced graph of distinct odd Fibonacci primes under the adjacency rule $\gcd(\pi(p),\pi(p'))>2$. Assign a distinct auxiliary prime to each vertex and each edge, all larger than $\max(19,2|V|)$. At vertex $v$ multiply its private prime by the primes of its incident edges to obtain $n_v$. Each index has at most $|V|$ factors, so the supply lemma provides $p_v$ with period $2n_v$. Its private prime makes $n_v$ distinctive. Two periods share more than two exactly at the encoded edges. The empty graph on zero vertices uses no primes.

**PROVED (partition realization and optimality).** Given $r\ge1$, choose distinct auxiliary primes $s_i>\max(19,2r)$. Begin with distinct Fibonacci primes of periods $2s_i$. The joint period is $M=2\prod_i s_i$, and the $r$ independent origin-fixing reversals act faithfully. For each nonsingleton block $B$ of the desired partition, adjoin one prime of period $2\prod_{i\in B}s_i$. Each period divides $M$, is distinct from all the others and joins exactly its designated vertices. If there are $b$ blocks, the before and after group orders are $M2^r$ and $M2^b$. To get a nonsingleton block one must join its previously isolated old vertices using at least one new vertex in that final component. Different final components require different new vertices, proving minimality even among arbitrary choices of new odd primes. For the one-block partition and $r\ge2$, one additional prime realizes the full drop $2^{r-1}$.

**REFUTED (monotonicity under divisibility).** Even at fixed orbit length the isometry count can fall when the modulus grows. The least possible odd squarefree terminal modulus is $165$. Going from $33=3\cdot11$ to $165$ changes periods $(8,10)$ into $(8,10,20)$. Both joint periods equal 40 and the origin stabilizer drops from four to two. At least three prime factors are needed for a drop. The only smaller odd squarefree integer with three prime factors is $105=3\cdot5\cdot7$, whose periods $8,20,16$ are already joined pairwise.

For a three-coordinate example, the primes $11,29,199$ have periods $10,14,22$. Every row below has exactly 770 joint states.

| Extra prime | Extra period | Reversals it couples | Origin stabilizer order |
|---|---:|---|---:|
| none |  | none | 8 |
| 71 | 70 | 11 and 29 | 4 |
| 331 | 110 | 11 and 199 | 4 |
| 229769 | 154 | 29 and 199 | 4 |
| 3851 | 770 | all three | 2 |

## Growth with a bound on the modulus

Define $R(X)$ to be the largest binary rank of the origin stabilizer among odd squarefree $3\le N\le X$. The pointwise ranks fluctuate, but their upper envelope admits unconditional bounds. For all sufficiently large $X$ and some absolute constants $a,b>0$,
$$
 a\sqrt{\frac{\log X}{\log\log X}}\ \le R(X)\le b\frac{\log X}{\log\log X}.
$$

**PROVED.** For the lower bound take the first $r$ primes $q_i\ge5$ and choose a prime $p_i\mid L_{q_i}$. As proved below, $\pi(p_i)=2q_i$. These periods give $r$ independent reversals and $\log\prod_i p_i <(\log\varphi)\sum_i q_i=O(r^2\log(r+1))$. For completeness the elementary estimate $q_r=O(r\log(r+1))$ follows from $4^m/(2m+1)\le\binom{2m}{m}\le (2m)^{\pi_{\rm primes}(2m)}$, where $\pi_{\rm primes}$ counts primes. Each prime power contributes at most one per exponent to the binomial valuation by the factorial formula. Taking $r$ a sufficiently small constant times the displayed square root yields the first inequality. For the upper bound $r$ components need at least $r$ distinct prime factors of $N$, so $N\ge (r+1)!$. Taking logs gives the second inequality. The two bounds concern a maximum over moduli, and their orders leave a genuine gap.

## The first prime cutoffs realizing all five- and six-vertex graphs

Factor a period $m$ into its set of marks $S(m)=\{q:q\text{ odd prime},q\mid m\}\cup\{4:4\mid m\}$. Adjacency is exactly nonempty intersection of these sets. An induced star centered at $p$ needs a distinct mark of $\pi(p)$ for each leaf. Conversely, whenever there are at least two marks, every mark can serve as a separate leaf in the unrestricted odd-prime graph. The prime $3$ has period $8$, and $19$ has period $18$, isolating the marks $4$ and $3$. For any prime $q\ge5$, $L_q$ is odd and exceeds one. A prime divisor of $L_q$ has period $2q$ because its period divides $2q$, is even, and $Q^2\ne I$ in every characteristic. These leaves have disjoint mark sets and each differs from the center. Thus the maximum number of independent neighbors of any center with at least two marks equals its mark count.

**FINITE-EXACT.** Among odd primes $p<857$, every period has at most three marks. At $857$ the period is $1716=4\cdot3\cdot11\cdot13$. The primes $3,19,199,521$ have periods $8,18,22,26$, giving four independent neighbors. The replay finds all of the other 33 five-vertex graph types below $857$. Hence $857$ is the least cutoff realizing all 34 five-vertex types. The lower bound uses every odd prime below the cutoff. For the upper bound it suffices to enumerate all five-element subsets of the odd primes through 83 together with $103,131,199,211,311,433,521,571,857$. Isomorphism types are computed by all 120 relabellings of each five-vertex mask.

**FINITE-EXACT.** For six vertices the least cutoff is $13{,}397$. All smaller odd primes have at most four marks. The first five-mark period is $\pi(13{,}397)=26{,}796=4\cdot3\cdot7\cdot11\cdot29$. The primes $3,19,29,199,59$ are five independent leaves, with respective periods $8,18,14,22,58$. The replay classifies the $2^{15}$ six-vertex labelled graphs under all $6!$ permutations and directly validates prime witnesses for each of the 156 types. Of these, 155 occur below $13{,}397$. Its embedding search only prunes candidates when the number of marks cannot cover the target vertex’s neighbors by cliques, or a proposed pair has the wrong adjacency. Every prime from 3 to the cutoff is included in the lower-bound check. The search for witnesses uses a smaller explicitly listed host.

Run `python3 -B arithmetic_replay.py` from this directory. The program also checks the sign formula against direct time multipliers for all 1,000 unordered lists of one to four periods in $3,\ldots,12$, enumerates every isometry as a permutation for four small controls, and prints the actual multipliers for all five partitions in the table. [Replay](arithmetic_replay.py)

Replay SHA-256 is `691c773ae8d3e6ee8348cbbc9c9ff304d5d565eb353995569d05a8573016e9d6`. Its standard output SHA-256 is `86d3f43d46036ae386a2ad4b7006cceb71c82afd9c03e2029edd652f1ee612ca`.

**OPEN here.** For $k\ge7$, determine the least cutoff above which all $k$-vertex graphs occur as induced subgraphs of the odd-prime Pisano graph. The construction gives finiteness. The star bound supplies an obstruction for each candidate cutoff. Obtaining sharp size bounds also requires simultaneous availability of leaves below the same cutoff. The asymptotic order of $R(X)$ is a separate open question here.
