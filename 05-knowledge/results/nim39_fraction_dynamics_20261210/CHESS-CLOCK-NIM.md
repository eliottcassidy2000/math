# What a chess scan can evolve, and a normal-play realization of the 39 decomposition

A static measurement with 39 independent bits can carry **zero** autonomous bits under the 65-site Rule 90 clock. A 61-bit measurement carries 48. The most informative incomplete scans have rank 63 and carry exactly 56 autonomous bits. This statement covers nonlinear statistics of a scan. There is also an explicit impartial game on two copies of this board with exactly the same three heap capacities as the odd-function fraction machine modulo 39 at precision four. [Physical clock](RULE90-CLOCK.md) · [Signed fraction game](FRACTIONS.md#modulus-39-gives-one-losing-precision)

## The maximal information which can evolve from scans alone

Let $V$ be a finite binary state space, $H$ an invertible linear update of finite order, and $O$ a linear record. Write $K=\ker O$. An autonomous statistic is any function $f$ of $O(x)$, with any finite alphabet, for which the next value is determined by the current value at every initial state. Then every such statistic factors through
$$
                         V\big/\sum_{j}H^j K .
$$
This quotient itself is an autonomous statistic of the record. Indeed, if $f(x)=f(x+k)$ then deterministic propagation gives $f(H^jx)=f(H^jx+H^jk)$, and $H^j$ is surjective. Fibers are therefore unions of cosets of the stated sum. Conversely the quotient is determined by $O$ and $H$ descends to it. The same proof applies to nonconsecutive frame sets by taking their joint record as $O$.

**FINITE-EXACT with complete linear certificate.** There are two irreducible temporal factors of the even 65-site clock, with residue fields $\mathbb F_4$ and $\mathbb F_{64}$ from the roots of orders 3 and 9, respectively. In every nonempty set of frames the two surviving multiplicities of the maximal autonomous quotient agree, say $(r,r)$. Therefore the quotient always has $8r$ independent bits.

| Sample times modulo 9 | Independent bits read | Copies of each temporal factor | Autonomous bits |
|---|---:|---:|---:|
| One frame | 39 | 0 | 0 |
| Pair at gap $\pm1$ | 55 | 1 | 8 |
| Pair at gap $\pm2$ | 61 | 6 | 48 |
| Pair at gap $\pm3,\pm4$ | 63 | 7 | 56 |
| Any incomplete triple | 63 | 7 | 56 |
| Any complete record | 64 | 8 | 64 |

For each set of sampled times solve the actual four-family line-read equations, append the known parity bit, and span the nine time translates of the resulting kernel. The projector $I+H^3+H^6$ is identity on the order-three component and zero on the order-nine component. Subtract the two projected ranks from 16 and 48 and divide by the respective field degrees. The complete replay covers all 511 nonempty masks. For one frame the successive dimensions of the translated-kernel sum are $25,41,55,63,64$, proving the asserted destruction of every nonconstant autonomous statistic. Observing four successive frames, by contrast, determines the entire state. [Proof of the scan kernels by chess ghosts](CHESS-CLOCK-GHOSTS.md)

## When actual convolution moves give Nim

**PROVED.** Play on a physical word of 65 bits with overall sum zero. Let a move be an idempotent binary convolution which removes at least one currently active spatial irreducible factor and leaves every other active factor unchanged. These are literal shift-invariant XOR masks on the same circle. Use either of two rules:

* In the first game, the factors removed in one move must have the same temporal order under the seven-tick stroboscope.
* In the second game, all active spatial factors are eligible in one move.

A nonzero spatial factor contributes one available unit regardless of its field degree. The coprime factors of $X^{65}-1$ allow arbitrary choices of zeros and ones in their field coordinates, so every permitted removal is realized by one convolution. The first game is exactly two Nim heaps counting the active spatial factors of temporal orders 3 and 9. The second is one heap counting all active factors. The identification concerns labeled heap-count move quotients. It also preserves the normal-play Sprague–Grundy values.

Start with two adjacent occupied sites, the word $1+X$. It is active on all six nontrivial spatial factors. Spatial order 5 contributes a single factor of binary degree 4, spatial order 13 a single factor of degree 12, and order 65 four factors of degree 12. This follows from the orders of 2 modulo $5,13,65$, namely $4,12,12$. The order-three temporal sector has dimension 16. It contains the degree-four spatial factor since $9\nmid2^4-1$, and must contain precisely one degree-twelve factor. The remaining four factors have temporal order nine. Explicitly the product of the short factors is `0x187c3` in low-coefficient binary notation, with factors `0x1f` and `0x14e5`. Hence the first game starts with heaps **2 and 4**, of combined nimber 6, and the second with one heap of size **6**.

Take the disjunctive sum of these two physical initial positions. Its complete heap quotient is $(2,4,6)$ and it is losing. On the odd functions on $\mathbb Z/39$, multiplication of addresses by the ordered fraction $2/1$ folds the order-3, order-13 and order-39 address layers into signed cycles of lengths $1,6,12$. At coefficient precision $2^k$ the respective maximal difference-iteration heaps have capacities $k,2k,2(k+1)$. Thus at $k=2$ both the maximal capacities and **every legal single-heap decrease** match the two physical cellular boards. It is the unique precision with this match. This connects the 39 signed-address decomposition and the $8\times8$ binary board by an actual normal-play equivalence. Changing the filters from spatial convolutions to arbitrary maps that commute with time would allow mixing distinct spatial factors and changes the legal moves.

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/clock_observers.py` for the complete scan certificate and the spatial-factor checks.

## A normal-play primality test and its unique two-heap exception

**PROVED.** Use the same two physical convolution games and start each at $1+X$ on a general circle $q^2+1$, $q=2^m$. Use the $(q-1)$-tick Rule 90 clock to define the removal families. The first game has precisely one nonempty heap for each divisor $d>1$ of $q+1$, labeled by the exact temporal order of the corresponding spectral phases. Thus exactly two different temporal heaps occur **only at $q=8$** among all powers of two. Indeed the clock spectrum contains every nontrivial $(q+1)$st root, so two nontrivial divisors mean $q+1=p^2$ for a prime $p$. Since $(p-1)(p+1)=2^m$, the even factors differ by two and must be 2 and 4, giving $p=3$. Hence the above three-heap realization of the signed fractional decomposition actually singles out the eight-by-eight board from the entire clock family.

On the Fermat tower, where $m$ also is a power of two, the disjunctive sum of the two initial boards is **losing if and only if $2^m+1$ is prime**. Every nonidentity spatial root $x$ then has Frobenius orbit length $4m$: $x^{2^{2m}}=x^{-1}\ne x$, while the field degree divides the power of two $4m$. The heap at $d$ consequently has size $a_d=q\varphi(d)/(4m)$ because each nontrivial temporal eigenvalue occurs $q$ times. The unrestricted second board has the single heap $A=\sum a_d=q^2/(4m)$, a power of two. If the order is prime there is one colored heap $A$ and the two cancel. If the order is composite every $a_d<A$, so their XOR lacks the top bit of $A$ and the unrestricted heap supplies a nonzero nimber. This is a normal-play prime detector independent of whether more Fermat primes exist. At the first composite $q+1=641\cdot6700417$ the three heaps are $2^{25}$ times $640,6700416,4288266240$, the fourth is $2^{57}$, and the total nimber is $2^{58}-2^{33}$. The off-tower $q=8$ loses with composite order 9, so the dyadic hypothesis on $m$ matters. [Spectrum and equal multiplicities](RULE90-CLOCK.md)

There is also an arithmetic formula for the heap sizes away from the tower. Put $s\mid m$ with $m/s$ odd. The number of spatial factors of binary degree $4s$ in the $d$-heap is
$$
 \frac{\varphi(d)}{4s}\sum_{t\mid s,\ s/t\ {\rm odd}}\mu(s/t)2^t\mathbf1_{d\mid2^t+1}\qquad(d>1).
$$
For a nontrivial upper root $x$, Frobenius to the power $2m$ acts by inversion, so the order of Frobenius is $4s$ with $m/s$ odd. Inside the upper subcircle associated to $t$ with $m/t$ odd, $y=x+x^{-1}$ lies in $\mathbb F_{2^{2t}}$. There $y^{2^m-1}=y^{2^t-1}$. Thus the count with spatial degree dividing $4t$ and temporal order $d$ is precisely $2^t\varphi(d)$ if $d\mid2^t+1$, zero otherwise. Conversely a root of spatial degree dividing $4t$ in the large circle belongs to this subcircle: on $\mathbb F_{2^{4t}}$ its large involution equals the $2^{2t}$-power involution. Möbius inversion over the odd quotients gives the formula. At $m=3$ it recovers the capacities 2 and 4 without factoring any binary polynomial.
