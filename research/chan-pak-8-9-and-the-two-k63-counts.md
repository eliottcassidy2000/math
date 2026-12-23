# Chan–Pak at 8 and 9, from two sorts of K-group to actual paths

**Status.** [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains **OPEN**. The strongest steps here are

* [Every sufficiently large target has literal $+2$ pairs on both sides within $N^{3/10+o(1)}$](chan-pak-uniform-three-tenths-window.md), with a [linear-width residue construction](chan-pak-packed-period-wheel.md) in particular for moduli $2^i-1$.
* [The precise two-step obstruction to a ternary induction](chan-pak-consecutive-tripling-obstruction.md) forces the exceptional $23\to73\to221$ family and has just one square-sum contact.
* [At a prescribed number of vertices the normalized count can approach 23 from either side with prescribed low bits](chan-pak-factorial-simplex-tuning.md).
* Below, the finite-field special values for cycle packings give a restricted class of integers for which the two Chan–Pak exceptions are **exactly** right.

The inherited mechanism is [THM-002, odd-cycle collections](../01-canon/theorems/THM-002-ocf.md). The hostile cases are [THM-1370, the all-order omissions 7 and 21](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). The warning from [THM-4885, join representation mass](../01-canon/theorems/THM-4885-one-apex-join-representation-mass-pi2-over-12.md) is that multiplicities and congruences do not imply coverage. The additional information used here is the exact number of cycles in a packing and the sum of the two addresses of a switch.

## 1. Both signs of the finite-field formula

Write $I_T(z)=\sum_j\alpha_j z^j$, where $\alpha_j$ counts collections of $j$ disjoint directed odd cycles of length at least three, modulo cyclic rotation and reordering. Thus $\alpha_0=1$ and $H(T)=I_T(2)$ is the ordinary Hamilton path count. For $k\ge1$ set

$$U_k(T)=\prod_{j\ge0}(2^{k+j}-1)^{\alpha_j},\qquad
V_k(T)=\prod_{j\ge0}(2^{k+j}+1)^{\alpha_j}.$$

**CITED interpretation.** The [finite-field packing zeta construction](../05-knowledge/results/chanpak_absolute_cycle_packing_zeta_20261128/README.md) has one affine $j$-space per packing. Over the extension of degree $a$ it has $I_T(2^a)$ points. Expanding the exponential zeta series gives $\prod_j(1-2^j t)^{-\alpha_j}$. The absolute reciprocal at $t=2^k$ is $U_k$ and at $t=-2^k$ it is $V_k$. The second specializes the quadratic sign twist, multiplying the degree-$a$ trace by $(-1)^a$.

[Elmanto and Zhang, Theorem 1.1 and the finite-field formula immediately preceding it](https://arxiv.org/pdf/2405.03578#page=2), give precisely these local factors. At $i=k+j$ the ordinary group $K_{2i-1}(\mathbf F_2)$ has order $2^i-1$. With the sign character $\sigma$ of $\mathrm{Gal}(\mathbf F_4/\mathbf F_2)$, the equivariant group $\pi_{2i-1}^{C_2}(K(\mathbf F_4)\otimes S^{1-\sigma})$ has order $2^i+1$. Both corresponding positive even groups vanish. This uses the finite-field case of the generalized Quillen–Lichtenbaum comparison. All the remaining steps use integer factors. No equivariant structure on the tournament is required.

### A restricted Chan–Pak theorem

**PROVED.** Every $V_k(T)$ is an ordinary tournament count. Among all $U_k(T)$, the failures are exactly

| $k$ | condition on $T$ | failed count |
|---:|---|---:|
| 2 | exactly one directed odd cycle | 21 |
| 3 | transitive | 7 |

For $k\ge4$ the two signs can even be realized at the same order $\sum_j(k+j+2)\alpha_j$ by changing two apex incidences per packing.

*Proof.* Ordered joins of tournaments multiply their counts because every path exhausts earlier blocks before later ones. On a transitive word with one extra apex, bit 1 meaning the apex wins, the word $10^i$ gives $2^i+1$. This follows by splitting into two increasing runs, or from the binary inversion formula. For $i\ge4$ the [Mersenne construction](euler-chan-pak-one-apex-mersenne-height.md) uses the same length $i+1$ and changes two reflected zero bits to ones, giving $2^i-1$. The first two minus factors are 1 and 3. Thus the only problem is the factor 7 at $i=3$.

Use the ordinary counts $49,63,105,343$ supplied by [THM-1370, small spectrum](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). Every power $7^s$ with $s\ge2$ follows by writing $s=2a+3b$. If there is a single factor 7, consider the following cases.

* At $k=1$ its appearance requires a disjoint pair, so at least two single cycles supply $3^2$. Combine these factors into 63.
* At $k=2$ exactly one single cycle gives $I_T=1+z$ and the product 21.
* At $k=3$ a single cycle anywhere supplies a factor 15, making $7\cdot15=105$. With none, there is no triangle and the tournament is transitive.

Both excluded products occur as products, for instance from the directed triangle and a singleton respectively. They cannot occur as path counts by the all-order omission theorem. $\square$

This gives many composite targets. For high $k$ a prime product can come only from the empty packing alone, hence an individual $2^k\pm1$. This is a sharp limit on using the product construction for the missing prime cases.

### One special value determines the packing polynomial

**PROVED.** With $k$ known, $V_k$ determines all $\alpha_j$ for every $k\ge1$. So does $U_k$ for every $k\ge2$.

Compare two products and take the largest differing index $j$ (necessarily positive). Put $i=k+j$. For the minus factors a primitive prime of $2^i-1$ detects exactly this difference after higher factors cancel, by [Bang–Zsigmondy, Smyth Theorem 13](https://webhomes.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6). The only possible exception is $i=6$. There the identity $63=3^2\cdot7$ uses the earlier index 2, which is absent or has fixed multiplicity since $k\ge2$. No other preceding factor at indices 3, 4, 5 can remove the 3-adic obstruction after fixing index 4. Indeed the primes 31 and 5 first fix indices 5 and 4 separately, then valuation at 3 fixes index 6. For the plus sign a primitive prime at $2i$ divides $2^i+1$ and no earlier plus factor. Only $i=3$ needs care. The factor 9 then has no adjustable earlier factor containing 3 because index 1 is absent or fixed. This proves the assertion. At $k=1$ for the minus sign the formal relation $z^5-z^2-2z$ in the exponent array is invisible. This gives no assertion of realizability of both arrays by tournaments.

Consequently, an ordinary Hamilton count of the constructed join recovers the original $H(T)$ by this decoding, with the chosen $k$ and sign supplied. It can lose the entire arrangement of cycles with the same packing counts.

## 2. The $K_{61},K_{63}$ ratio reads the Collatz address of a physical flip

For the [Farey flip before specialization](../05-knowledge/results/chanpak_absolute_cycle_packing_zeta_20261128/README.md), take physical addresses $2a,2b$ and $m=a+b$. The two tournaments $T_-,T_+$ differ in a single arc, with

$$I_+(z)-I_-(z)=z\left[1+(z-2)(2+3m)\right]=(3m+2)z^2-(6m+3)z.$$

At 2 the difference is always two. At 1 it is $-(3m+1)$. Now take $k=30$ so that the two changing coefficients refer to exactly the requested K-degrees. All other factors cancel, giving

$$
\frac{U_{30}(T_+)}{U_{30}(T_-)}
=\frac{4294967295^{3m+2}}{2147483647^{6m+3}},
\qquad
v_5\left(\frac{U_{30}(T_+)}{U_{30}(T_-)}\right)-1=3m+1 .
$$

The coefficient is exactly one because $v_5(2^{32}-1)=1$ and $v_5(2^{31}-1)=0$. This is the same valuation that pays for the ninth step of the [binary affine chain](quillen-five-frames-and-binary-matrix-ranks.md). It recovers the sum line lost by the ordinary difference. On the twisted ratio the 5-valuation is zero. The prime 65537, primitive at 32, also measures $3m+2$ on the ordinary ratio, while its first appearance gives no $A_5$ step.

**Consequence for the uniform window.** For any fixed odd $q$, one can prescribe this valuation minus one modulo $q$ precisely in the image $1+3(\mathbb Z/q)$, while finding the physical pair on either side of every large target in the three-tenths window. Just choose $m$ first in the desired residue class in the [crossing lemma](chan-pak-uniform-three-tenths-window.md), without a separate output constraint. For a simultaneous prescribed $L$ modulo a fixed $M$, at $29\mid M$ use the exact compatibility condition
$$m^2+m+28-L\text{ is a square modulo }29\text{ (zero allowed)}.$$
Indeed $L\equiv m^2+m+28-(2a-m+2)^2\bmod29$ by completing the square. If a compatible $m$ exists choose it modulo $\mathrm{lcm}(q,29)$. In the [packed wheel](chan-pak-packed-period-wheel.md) choose the starting $a$ of the correct residue in place of zero using its 29 choices of upper quotient. The tail change adds 29, and all internal switches preserve this residue. This proves sufficiency as well as necessity. The operation $3m+1$ is one exact readout. This statement imposes no unproved iteration assumption about Collatz.

## 3. The three neighboring pairs are the beginning of an alternating law

For $j\ge0$ put $q_j=7\cdot3^j$, $a_j=(q_j-1)/2$, $b_j=a_j+1$. Write $c(d)=\sum_{h\ge0}\lfloor d/(4\cdot5^h)\rfloor$. The [affine chain theorem](quillen-five-frames-and-binary-matrix-ranks.md) identifies $c(d)$ with the maximum number of transitive $A_5$ quotients in dimension $d$.

| $q_j$ | $(a_j,b_j)$ | $(c(a_j),c(b_j))$ | ordinary count $q_j$ attainable? |
|---:|---|---|---|
| 7 | 3, 4 | 0, 1 | no |
| 21 | 10, 11 | 2, 2 | no |
| 63 | 31, 32 | 8, 9 | yes |
| 189 | 94, 95 | 27, 27 | yes |

**PROVED.** The increase $c(b_j)-c(a_j)$ equals $[j\text{ even}]$ throughout the ladder. In fact $q_j\equiv7,5\bmod8$ alternately. Thus only even $j$ have $4\mid b_j$. For those $j$, $7\cdot3^j\equiv\pm2\bmod5$, so $5\nmid b_j$. The valuation $v_5(2^{b_j}-1)$ is exactly one. On odd $j$ it is zero. The earlier [square-sum restriction](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md) implies that an edge between upper endpoints requires **both** affine jumps. The first example is $4+32=36$. This is necessary and insufficient, as $4+284=288$ at $j=0,4$ illustrates. The same jump occurs at 7 and 63 despite their opposite path status. The inherited 63 witness followed by directed triangles gives all later ordinary counts.

The passage $a'=3a+1,\ b'=3b-1$ is the addition branch of the [four operations](operation-tetrahedron-dyadic-sheet-collisions.md) on the two addresses for the same odd number. For the product branch, $f(t)$ is the odd member of $\{t,t+1\}$ and $g(t)=\lceil t/2\rceil$, so $fg=T_t$ is triangular. For **any** odd $q=2a+1$ the [signed eighth of the multiplication table](../05-knowledge/results/blue_gate_collatz_octant_20261130/README.md) consists of $1\le u\le v\le a$. There are $T_a$ cells by either summing row lengths or counting two-element multisets. Recover the nonzero-index square by two signs and transpose, giving $8\binom a2+4a=4a^2$ entries with the diagonal correction. Thus for the [Moore odd-leg parameter](../05-knowledge/results/odd_leg_fifteen_chanpak_20261203/README.md),

$$
D(q)=\frac{q^2+3}{4}=1+a(a+1)=1+2T_a .
$$

This is the common triangular seed. The simplex operation sums the layer sizes $1,\ldots,a$, while the polygonal operation changes the shape with $P_s(a)=a+(s-2)T_{a-1}$. A signed multiplication is odd in each input modulo $q$ and symmetric in the two inputs. These symmetries explain the wedge count. Neither the wedge nor the degree parameter asserts existence of a Moore graph. For example $D(9)=21$ is an omitted count and $D(15)=57$ is attainable. The [signed Collatz gate](../05-knowledge/results/blue_gate_collatz_octant_20261130/WALKS.md) additionally needs the negative first return and full traversal. At 23 the order of 2 is 11 and $2^{11}\equiv1$ gives the wrong sign, even though 23 is an ordinary Hamilton count. This separates the arithmetic walk from the tournament it labels.

The [shared-triangle obstruction](chan-pak-consecutive-tripling-obstruction.md) explains a stronger role for 23 and 8, 9 in actual extensions. Its square contact forces the neighbors of 9 in a difference of squares, so only $2^3=8$ works. This is the specific consecutive-powers mechanism behind the Catalan comparison. The elementary proof there does not require a general theorem on consecutive powers.

## 4. What would finish the problem?

It suffices to construct all odd prime counts $p\ne7$ and $7p$ for those $p$ with $p\ne3,7$, retaining the small counts $49,343,63$. Indeed split any odd integer as $7^a m$ with $7\nmid m$. If $a\ge2$ use $49,343$ for all the sevens. When $a=1$, a prime divisor of $m$ above three supplies a $7p$ factor. Otherwise $m=3^b$, and $b\ge2$ gives 63. The exceptions are exactly the two small remaining cases. The converse is immediate. This is the repo's prime and sevenfold-prime reduction. The estimate for every large target now leaves a precise problem of hitting the correct residual inside some address block, or finding other constructions for the targets the blocks skip.
