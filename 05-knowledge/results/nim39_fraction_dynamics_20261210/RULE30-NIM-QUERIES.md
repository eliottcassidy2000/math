# Five Nim queries recover a center bit, and an optimal split for the collision current

**PROVED.** The center bit and a particular family of four-bit XORs have equivalent linear-time, sublinear-time and subpolynomial-time access on the prize kit's one-tape model. Five nonadaptive queries suffice. Five is optimal when the underlying sequence is unknown and the only operations on it are the specified queries and four anchor bits.

**PROVED for the physical Rule 30 recurrence.** A separate reduction to coefficients of sparse-time collision currents has an exact optimum for the number of offsets retained by the light-cone cutoff. Its average over all inputs of at most $L$ bits grows as $((1+\sqrt{17})/4)^L$. **OPEN.** Neither the unknown-table lower bound nor the offset count lower-bounds the runtime of the fixed Rule 30 center. No prize is claimed.

## Which time bound?

The [official prize page](https://rule30prize.org/) concerns the single-seed center. The [2019 formulation](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/) excludes a finite correct machine with finite $\limsup T(n)/n$. The [kit's formal definitions at revision 4eb0a06](https://github.com/WolframInstitute/Rule30PrizeKit/blob/4eb0a06afe64659d16263168aa14e9f9630764c9/lean/Ruliology/CellularAutomata/Rule30Problem3.lean#L45-L127) specify a deterministic one-tape Turing machine with finite states and alphabet, binary input least significant digit first, zero represented by blanks, and a Boolean halt answer. Counting steps, the three questions exclude machines in the following classes.

| Kit statement | Excluded time bound |
|---|---|
| Problem3 | $C(n+1)$ for some fixed $C$, the 2019 asymptotic bound in this model |
| Problem3Verbal | $o(n)$ |
| Problem3Robust | $n^{o(1)}$ |

The [kit README](https://github.com/WolframInstitute/Rule30PrizeKit/tree/4eb0a06afe64659d16263168aa14e9f9630764c9#readme) routes Problem 3 through its partial-result checker. This note is a mathematical argument with a Python replay. For the different possible runtime quantifiers see [THM-4048, §5](../../../01-canon/theorems/THM-4048-rule30-periodicity-balance-and-model-firewalls.md#5-prize-3-the-model-fork-is-load-bearing).

## Two ways to read a losing position

Work first with an arbitrary bit sequence $c_0,c_1,\ldots$ and supply the fixed anchors $c_0,\ldots,c_3$. On indices at most $n$ allow two types of query.

* An ordinary query XORs four entries whose **distinct** indices XOR to zero.
* A translated query $B(v)$ XORs the entries at $v,2v,3v,4v$ for positive $v$ with no adjacent binary ones. Call such a number separated, and include zero among separated numbers for use in formulas.

Subtracting $v$ from the four addresses in $B(v)$ gives $0,v,2v,3v$, an ordinary Nim plane since $v\mathbin{\&}2v=0$. Write $A(v)$ for that ordinary read. Then
$$
 A(v)\oplus B(v)=c_0\oplus c_{4v}.
$$
Use $A(0)=B(0)=0$ without a query. Ordinary reads alone lose every XOR-linear function of the index, including each index bit above the two anchor bits. The translation is what retrieves the missing information.

Split the binary digits of $\lfloor n/4\rfloor$ alternately, so
$$
 n=4(a+2b)+s,\qquad 0\le s<4,
$$
where $a,b$ have only digits zero and one in base four. The four addresses $n,4a,8b,s$ XOR to zero. Write $M_s(a,b)$ for the XOR of their values. If two addresses coincide, the other two also coincide, making the result zero without a query. In all cases
$$
 \boxed{c_n=M_s(a,b)\oplus c_s\oplus A(a)\oplus B(a)\oplus A(2b)\oplus B(2b).}
$$
All maxima are at most $n$. Across $0\le n\le N$ there are only $O(\sqrt N)$ distinct translated reads in this construction, because each of $a,b$ has at most $\log_4 N+O(1)$ binary choices of digit.

**Runtime equivalence.** Encode a query by a type tag and a fixed number of least-significant-first binary fields separated by delimiters. Use its largest address $m$ as cost parameter. Existence of an exact uniform machine for all valid queries within any one of the three time classes above is equivalent to existence of such a machine for $c_n$. One direction uses four center evaluations. The reverse uses the displayed formula. A bound $T(m)$ in any of the three classes has $\max_{m\le n}T(m)$ in the same class by absorbing finitely many exceptions. The four fixed anchor bits can be part of the finite machine.

These compositions work directly on one tape. Use a finite product alphabet with an input track, an origin mark and a work track. Copying, splitting and reformatting the $O(\log(n+2))$ digits costs at most $O(\log^2(n+2))$ by successive scans. Simulate each fixed subroutine on the work track, marking the contiguous interval of initialized or visited cells. Sweep it to clear the work and return to the origin at cost $O(T+\log(n+2))$ for a call of $T$ steps. This needs no free preprocessing or change of machine model. The equivalence applies in particular to the single-seed center and to the smaller bank of just the reads used in the formula.

### Why four queries cannot always suffice

**PROVED in the unknown-sequence model, even with adaptive queries.** Take $n=7\cdot4^\ell+1$ with $\ell\ge2$ and put $D=4^{\ell-1}$. On any accepting or rejecting transcript the requested coordinate $e_n$ must be in the binary span of its query vectors and the anchors. Otherwise some difference vector annihilates all those reads and anchors but flips $c_n$, preserving the transcript. Repeated query vectors may be canceled.

Project $e_j$ to the binary digit vector of $\lfloor j/4\rfloor$ and extend linearly. The anchors and all ordinary queries vanish. Each $B(v)$ projects to $v$ by the identity for $A(v)\oplus B(v)$. Thus the chosen translated parameters must XOR to $7D$, requiring at least two. No translated read contains $n$, which is odd, not divisible by three and has adjacent ones.

* With two parameters, their high digits must split the three ones of $7D$ alternately. The two values are $q=5D+u$ and $r=2D+u$ for the same $0\le u<D$. Their eight entries are distinct and unanchored. Indeed $2<q/r<4$, and $3v$ always contains adjacent ones for separated $v>0$, unlike $v,2v,4v$. Those eight plus $n$ need at least three ordinary queries by support size.
* With three parameters, each $3v$ occurs just once, and $4v_{\max}$ also occurs once. If $v=1$ occurs its $3v$ is anchored, but then its $4$ is private since the other two parameters must each be at least $2D$ to supply the two highest adjacent bits. Thus at least four unanchored entries survive besides $n$. One ordinary query cannot cancel them.
* Four translated queries alone miss $n$.

A faster algorithm for the physical center may inspect its defining dynamics. The five-query lower bound makes no claim about such algorithms.

## The actual eight by eight board

Take $a,b$ in the ordered list $0,1,4,5,16,17,20,21$ and set $C_s(a,b)=c_{4(a+2b)+s}$. The sign matrices $(-1)^{M_s}$ and $(-1)^{C_s}$ differ only by row and column sign flips, so all real singular values coincide. Over the binary field the correction has rank at most two.

**FINITE-EXACT for the first 256 single-seed center bits.**

| $s$ | Binary rank of $C_s$ | Binary rank of $M_s$ | $\det((-1)^{C_s})$ | Ones in $M_s$ |
|---:|---:|---:|---:|---:|
|0|8|7|128|30|
|1|7|8|0|29|
|2|7|6|0|35|
|3|6|6|−512|27|

For example the least number of products $f_i(a)g_i(b)$ whose XOR equals $M_1$ on this board is eight, by binary rank factorization. This is a restricted representation cost.

## Adaptive minimization of the collision-current stencil

Return to the isolated seed with $a_0(0)=1$, zero elsewhere, and $a_{t+1}(j)=a_t(j-1)\oplus(a_t(j)\vee a_t(j+1))$. Set $c_t=a_t(0)$. In the notation of [THM-4210, §1](../../../01-canon/theorems/THM-4210-rule30-lossless-dyadic-block-current-cartier-tree.md), work over binary Laurent polynomials with
$$
 Q=z^{-1}+1+z,\quad A_t=\sum_j a_t(j)z^j,\quad
 N_t=\sum_j a_t(j)a_t(j+1)z^j,\quad
 U_h(t)=\sum_{j=0}^{h-1} Q^{h-1-j}N_{t+j}.
$$
The physical law $A_{t+1}=QA_t+N_t$ gives $A_{t+h}=Q^h A_t+U_h(t)$. Split $n=x+y$ into two separated nonnegative integers. The central coefficient of $Q^n$ is one by symmetry and evaluation at $z=1$. Thus
$$
 c_n=1\oplus [z^0]U_y(x)\oplus
       \bigoplus_{r\in\operatorname{supp}(Q^y),\ |r|\le x}[z^{-r}]U_x(0).
$$
Indeed $U_x(0)$ vanishes outside $[-x,x]$. For separated $y$, Frobenius makes the support all sums of its set-bit values with independent coefficients $-1,0,1$. These are distinct since the lower set-bit values sum to at most one third of any given higher set-bit value.

Define the **offset count** $E(x,y)$ to be the number of indices in the last XOR. This counts the displayed cutoff exactly, including any retained zero coefficients. The separate scalar $[z^0]U_y(x)$ costs at most one more call. For $x>0$ the sharper support $[1-x,x-2]$ follows from the adjacent product, so that endpoint improvement alone removes at most three offsets. Further physical cancellations are possible.

### Exact optimum, even when the two summands can carry

Let $\tau(w)$ be the sum of $\lfloor L/2\rfloor$ over runs of $L$ ones in the binary word of $w$, the maximum number of disjoint adjacent pairs of ones. For separated $n$ put $z_*=0$. Otherwise let $P=2^p$ be the highest set bit of $n\mathbin{\&}(n\gg1)$, so bits $p+1,p$ are the highest adjacent pair, and put $z_*=n\bmod(2P)$. Then
$$
 \boxed{\min_{x+y=n,\ x,y\ \mathrm{separated}} E(x,y)=3^{\tau(z_*)}.}
$$

For separated $n$ use $x=0,y=n$. In all cases the offset zero occurs. Otherwise put all bits above $p$ into $y$. Split each run in $z_*$ alternately starting with its highest bit in $x$. Both words are separated, $P\le x<2P$, and the low part $y_0$ of $y$ satisfies $y_0<P$ and $x+y_0=z_*<2P$. Every low signed sum is retained. Any nonzero choice among the high digits contributes a nonzero multiple of $2P$, which the low terms cannot bring within $[-x,x]$. There are exactly $\tau(z_*)$ low bits in $y$. For example $n=43$ allows $x=1,y=42$ and just one offset despite the three ones of $y$.

For the lower bound allow arbitrary overlap between the two separated summands. A shared set bit generates a carry into the next position, where both inputs are zero. Carries therefore never propagate further. Each set bit in the output comes from a single $x$ bit, a single $y$ bit, or a shared pair one position below. Any disjoint pair of adjacent output ones needs at least one $y$ bit, since two consecutive single $x$ bits are impossible. Distinct pairs use distinct $y$ bits.

* If $x\ge2P$, all signed sums from the $y$ bits at positions $0,\ldots,p$ fit the cutoff. At least $\tau(z_*)$ such bits are required.
* If $P\le x<2P$, the bit $p$ of $x$ is set, so $y_p=0$ since $n_p=1$. All required bits below $p$ again fit.
* If $x<P$, the one at $p+1$ must come from $y_{p+1}$ since $x_p=0$ precludes a carry to $p+1$. Hence $y_p=0$ and the one at $p$ must be a carry. This requires $p\ge1$, $x_{p-1}=y_{p-1}=1$ and $n_{p-1}=0$. The top one of $z_*$ is isolated. The $\tau(z_*)$ pairs lie strictly below $p-1$, and all signed sums of their required $y$ bits fit since $x\ge P/2$.

This proves optimality for the stated cutoff.

### Average, worst case and a conditional algorithm

Removing the part of $n$ above $p$ discards isolated ones and the top one of the first run of length at least two. Thus $\tau(n)-1\le\tau(z_*)\le\tau(n)$. On all $L$-bit words, leading zeros allowed, let $F_L=\sum_{n<2^L}3^{\tau(n)}$. The suffixes $0,01,11$ give $F_0=1,F_1=2$ and $F_L=F_{L-1}+4F_{L-2}$. The mean optimal count is therefore $\Theta(((1+\sqrt{17})/4)^L)$. The worst for $L\ge1$ is exactly $3^{\lfloor(L-1)/2\rfloor}$, attained at $2^L-1$.

**CONDITIONAL.** Put $\alpha=\log_4 3$. Suppose an exact uniform one-tape evaluator returns a requested coefficient of $U_x(0)$ or the single center coefficient of $U_y(x)$ on the constructed splits in $O((n+1)^{1-\alpha})$ steps per call, given the binary parameters at scale $n$. Then the physical center is computable in $O(n+1)$ steps, negating the kit's Problem3. A little-oh bound gives a little-oh center algorithm too. Only the $3^{\tau(z_*)}=O((n+1)^\alpha)$ low signed sums need to be generated. A ternary counter and signed binary addition cost at most a fixed polynomial in $\log(n+2)$ per offset, absorbed since $1-\alpha>0$. Clear the subroutine track as above. The shifted current is a genuine remaining obstacle. For separated $n$ and the choice $x=0$, its center coefficient equals $c_n\oplus1$.

## Reproduction

Run **python3 -B [rule30_nim_queries.py](rule30_nim_queries.py)** from this directory. The script checks the formal Nim identity through $4095$, the lower-bound support test at $113$ against the full projected read bank, and both ranks and the sign determinants of all four boards. It compares the optimum against all 121,393 ordered separated pairs with sum below 4096, including overlaps, and checks the physical current reduction independently through time 255. The finite checks supply no bound on the complexity of the missing evaluator.
