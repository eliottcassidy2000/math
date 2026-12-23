# The exact target after the binary carry test

**OPEN.** [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks whether the ordinary directed Hamilton path counts $H(T)$ of finite tournaments are all positive odd integers except 7 and 21. With [THM-1370, the exclusions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and the [prime-atom reduction](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md), it suffices to find witnesses for $p$ and $7p$ for every prime $p>3$ except 7. Their inputs can differ.

## Which predictions survived the pull?

The starting point at 56352e449d was a [guaranteed near crossing](chan-pak-uniform-three-tenths-window.md), a possible missed integer at the crossing, the [failure of free positive digits after 23 → 73 → 221](chan-pak-consecutive-tripling-obstruction.md), and the underused [sum readout $3m+1$](chan-pak-8-9-and-the-two-k63-counts.md). The predictions made before updating to cc83fc85a8 lead to the following results.

| Prediction | Outcome and mathematical scope |
|---|---|
| A larger range of slopes permits one candidate. | **PROVED.** [One candidate](chan-pak-candidates-p23-and-xor.md) covers an entire complementary block, its mirror, and both ends of a literal switch, even at the peak. |
| The crossing blocks are too sparse for exact primes. | **PROVED.** The original region covers at most $X^{7/10+o(1)}$ targets at scale $X$. The [carry sieve](chan-pak-carry-sieve.md) extends the obstruction to any prescribed initial odd run substantially longer than $\log_2\log X$. |
| Nim weight and the sum carry freeze, while the positions retain information. | **PROVED.** The XOR determines the odd-run length. Positions give the full signed increment inside the block. Even on the central weight layer the digit interactions suffice to sieve actual pairs. |
| A second independent coordinate repairs the ambiguity. | **PROVED for residues.** [Reversal energy](chan-pak-neighboring-fibers.md) gives every marked pair modulo $N$ at width $O(\log N)$. [Local collision lines](chan-pak-local-sevenfold-counts.md) give at least $W^{5/4}/(\sqrt X(\log X)^{O(1)})$ distinct exact sevenfold partners in every interval of length $W$ between $C\sqrt X$ and $X/2$. |
| A local endpoint repair at 23 might produce three branches. | **PROVED in the square-sum graph.** The [common exit 553](chan-pak-23-squares-and-three-children.md) synchronizes three paths. The [two-edge construction](chan-pak-ternary-cuts-and-mixed-cycles.md) yields every positive integer with logarithmically many vertices. The 8 and 9 finishes are asymmetric. |
| Three children alone should leave holes. | **PROVED in two precise senses.** A separate triangle cannot give small positive excesses over tripling a strong tournament. In the square-sum construction one must retain the extra unit coordinate to implement $3m+d$. |
| A single 23-orbit should remember eleven digits and a parity check. | **REFINED.** The order-11 trace below and the constant word give a 12-dimensional binary space. [Exterior endpoint parity](chan-pak-23-bridges.md) distinguishes two completions when their total and their three child counts agree. |
| A three-edge trade could rescue exact digits. | **OPEN.** Allowing edits inside the parent changes the mixed-cycle comparison. There is no all-target trade here. |

## Why the alternating Nim word is the unique matching residue

At any odd modulus coprime to 3, the pairs $(P,7P)$ and $(B,B+2)$ can agree only at $(1/3,7/3)$. See the [full modulus classification, growth theorem and Padovan example](chan-pak-when-sevenfold-and-plus-two-agree.md). Take the Mersenne modulus $M_r=2^{2r-1}-1$ with $r\ge2$. The least positive representative of $1/3$ is
$$m_r=\frac{4^r-1}{3}=\sum_{i=0}^{r-1}4^i,\qquad 3m_r+1=2^{2r},\qquad 7m_r-(m_r+2)=2M_r.$$
Here $3m_r=2M_r+1$ and $m_r<M_r$. The Nim difference $m_r\mathbin{\rm xor}(m_r+2)$ is exactly 2. The Hamming weights are $r,r+1$. Yet the two upper integers differ by **two full moduli**. The first five pairs $(m_r,m_r+2)$ are
$$(5,7),\quad(21,23),\quad(85,87),\quad(341,343),\quad(1365,1367).$$
Thus the two exclusions turn up first at opposite ends of this matching test. This is a residue calculation. In particular it does not give tournaments for 7 or 21.

The first $r$ with $23\mid M_r$ is 6, since $\operatorname{ord}_{23}(2)=11$. Here $M_6=2047=23\cdot89$ and the pair reduces to $(8,10)$ mod 23. There are infinitely many **actual** paired counts $m_r,7m_r$ at arbitrarily deep levels of this 23-adic agreement. Indeed choose $r=2^k$, $k+1=110\cdot23^j$, $j\ge0$. The [Fermat product construction](../05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/CARRY_PARENT.md) realizes both, replacing the first factor 5 by 35 on the second board. Now $11\mid 2^{k+1}-1=2r-1$ by the order of 2 mod 11. Twice applying the odd-prime lifting formula gives
$$\nu_{23}(M_r)=1+\nu_{23}(2^{k+1}-1)=2+j,$$
because $2^{11}-1$ has valuation one. These examples use products, so they do not settle the indecomposable targets.

## From $K_{21}$ to the Paley endpoint bit

By [Quillen's finite-field calculation as recalled by Elmanto and Zhang](https://arxiv.org/pdf/2405.03578#page=2), $K_{21}(\mathbb F_2)$ is cyclic of order $2^{11}-1$. Choose an identification with the multiplicative group of $\mathbb F_{2^{11}}$ and a generator $\alpha$ of its order-23 subgroup. The subgroup is intrinsic. The chosen identification and generator are additional data.

For $t\bmod23$ put $w(t)=\operatorname{Tr}_{\mathbb F_{2^{11}}/\mathbb F_2}(\alpha^t)$. For $t\ne0$ its value is constant on each of the two doubling orbits, and $w(t)+w(-t)=1$, since the two trace sums together cover all 22 nonidentity powers. Choose $\alpha$ with $w(1)=1$. Then $w$ on nonzero differences is **exactly** the Paley arrow bit, and $w(0)=1$. Multiplication by seven exchanges the two orbits. Its square acts by the eighth Frobenius iterate since $49=3=2^8\bmod23$.

The span of the translates of $w$ has dimension eleven. These translates are evaluations of the linear forms $x\mapsto\operatorname{Tr}(\alpha^i x)$ on all $\alpha^t$. The powers span the field since $\alpha$ has degree eleven, and the trace pairing is nondegenerate (for nonzero $y$, $\operatorname{Tr}(y y^{-1})=1$). Each translate has even weight 12. The actual adjacency matrix removes the diagonal. In binary notation, if $M$ is that matrix then $I+M=J+M^\mathsf T$. The row space of $M^\mathsf T$ contains the constant word since each column sum is odd. Thus that row space is exactly the eleven-dimensional trace space plus the constant word. The transpose interchanges the two codes. The [Hamilton endpoint theorem](chan-pak-23-bridges.md) distinguishes the two seven-set completions of a named four-set by one exterior bit when the totals tie. This construction does not identify an unmarked $K$-group with a tournament.

## An exact question that remains

Any path from the three-child rule to primes must pay the cost of a return across a tournament cut. For a strong parent $A$ of order $a$ extended by a disjoint directed triangle, the [mixed-cycle theorem](chan-pak-ternary-cuts-and-mixed-cycles.md) forces at least $2\lfloor3a/2\rfloor C(A)$ excess unless the cut is ordinal, where $C(A)$ counts directed Hamilton cycles up to rotation. Consequently a proposed construction of a prime $p>3$ by this move must start with
$$H(A)\le\big(p-2\lfloor3a/2\rfloor C(A)\big)/3.$$
The least unresolved choice in that construction is the set of attainable **larger** excesses for a specified parent, keeping the endpoints of paths left over after deleting each mixed cycle. On the address side a genuine remaining question is whether short initial runs and multiple cores can control the integer quotient after fixing the residue. The obstruction for long runs, the positive almost-prime results, and the square-sum recursion leave that question open.

Each linked research note includes the reproduction command for its finite checks. All-size results are proved in the notes with the cited dependencies. No new formal proof or independent audit is claimed.
