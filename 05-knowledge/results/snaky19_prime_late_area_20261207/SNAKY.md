# Two simultaneous transports at 19

There are 19 local six-stone Snaky fork types. Their edit graph has components of sizes $10,3,3,3$ and has no automorphism of order 19. A different geometric object supplies the arithmetic bridge. Actual four-cell overlaps of translated Snaky placements contain a honeycomb with matchings $L_x\!-\!R_{x+c_j}$, $c_j=0,1,\rho$, where $\rho=e^{\pi i/3}$. Starting from an incoming color, a Collatz parity bit selects one of its two nonbacktracking continuations. This counts marked placement walks. Maker and Breaker legality would require the occupied and blocked cells as additional state. [Fork graph](../snaky_nineteen_ramanujan_clocks_20261207/README.md) · [Placement honeycomb and integer parity guards](../snaky_nonbacktracking_collatz_lift_20261208/README.md)

## The exact joint group and its fixed-time constraint

**PROVED.** Reduce the honeycomb coordinates in the Eisenstein ring modulo the norm-19 ideal with $\omega=\rho-1\mapsto7$, so $\rho\mapsto8$ in $\mathbb F_{19}$. Every pair consisting of a marked geometric transport in $\mathbb F_{19}\rtimes C_6$ and an inverse Collatz transport in $\operatorname{AGL}(1,19)$ occurs for some finite binary word. At every fixed length $n\ge25$ the exact constraint on a pair with multipliers $8^a,2^b$ is

$$
2b-a\equiv n \pmod 6.
$$

Both translation coordinates are then freely selectable. The depth 25 is sharp for this fixed-length saturation.

For the normalization, start on the left shore with incoming color 0. At a 1 turn increase the color by one mod 3 and at a 0 turn decrease it by one. Center the three edge offsets at $\bar c=(1+\rho)/3$, and measure displacement in units of $c_0-\bar c$. Thus the three normalized increments are $1,\omega,\omega^2$. Subtracting the centroid corresponds to shifting the right shore by a constant and leaves every same-shore displacement intact. After a turn by $e=\pm1$ the normalized translation is $\omega^e$ in the old frame, and the new multiplier relative to that frame is $-\omega^e$ because the shore reverses. The running multiplier records both the color and the shore.

For arithmetic use the accelerated forward branches $x\mapsto x/2$ and $x\mapsto(3x+1)/2$. Recording their inverses allows both coordinates to compose in prefix-first order: the map of an appended letter is multiplied on the right. A group element $(a,b;c,d)$ acts by the pair $(ax+b,cx+d)$, with the two arguments independent. The generators are

$$
g_0=(8,11;2,0),\qquad g_1=(12,7;7,6).
$$

The first multipliers generate $\langle8\rangle$ of order 6, and 2 generates the full unit group of order 18. In these logarithmic coordinates the two multiplier pairs are $(1,1),(-1,6)$. Their determinant is 7, invertible modulo 18, so they generate all of $C_6\times C_{18}$. The commutator $g_0g_1(g_1g_0)^{-1}$ translates by $(4,6)$. Conjugating it by an element with multipliers $(8,1)$ and subtracting the original translation supplies $(9,0)$; multipliers $(1,2)$ likewise supply $(0,6)$. These generate the entire two-dimensional translation group. This proves the direct-product claim, of order $6\cdot18\cdot19^2=38\,988$. Every inverse can be expressed by a positive power in this finite group.

For fixed time each generator increments $2b-a$ by one modulo 6, so an admissible phase has at most $6\,498$ states. **FINITE-EXACT.** From the identity, form the exact-length set $S_{n+1}=S_ng_0\cup S_ng_1$. The cardinalities at lengths 23, 24, 25 are $6\,355$, $6\,481$, $6\,498$. Right multiplication by $g_0$ alone maps an entire phase bijectively onto the next, proving saturation at every later depth. The same injection makes the sizes nondecreasing, proving sharpness. These attainable pairs count group elements once each. Their word multiplicities have additional structure.

## A balanced tensor with an exact error of one word

**PROVED.** Form words of length 36 by concatenating 18 pairs, each either $10$ or $01$. They all have 18 odd steps. Both pair types have geometric multiplier 1 and arithmetic multiplier 14, of order 18. The baseline $10$ has translations $(6,6)$; choosing $01$ instead adds $(4,6)$ before transport by the prefix. If the set of altered positions is $S\subseteq\{0,\ldots,17\}$ and $k=|S|$, the final multipliers are both 1 and the translations are

$$
x=13+4k,\qquad y=6\sum_{j\in S}14^j\quad\pmod{19}.
$$

Indeed the prefix multiplies the incremental arithmetic translation at position $j$ by $14^j$; the baseline arithmetic sum over a full period is zero. The 19 possible values of $k$ give 19 different geometric endpoints. Conditional on a particular endpoint, the exact number of words for each arithmetic translation is

$$
N_k(y)=
\begin{cases}
\bigl(\binom{18}{k}+18(-1)^k\bigr)/19,&y=0,\\
\bigl(\binom{18}{k}-(-1)^k\bigr)/19,&y\ne0 .
\end{cases}
$$

The powers $14^j$ range over all nonzero field elements. For a nontrivial additive character with primitive root $\zeta$ and frequency $u\ne0$ the subset generating polynomial is

$$
\prod_{t\ne0}(1+s\zeta^{ut})=(1+s^{19})/(1+s).
$$

Its coefficient in degree $k$ is $(-1)^k$. Orthogonality with the trivial character gives the formula. The argument works for every odd prime in place of 19 when the incremental translations run once through its nonzero residues. The native Snaky and Collatz generators supply that hypothesis here.

The norm-19 geometric displacement closes at $k=11$. Of the $31\,824$ words with this endpoint, $1\,674$ induce the identity on all arithmetic residues, and each of the 18 nonzero translations occurs $1\,675$ times and fixes no arithmetic residue. On the original integers each length-36 word is legal on its own class modulo $2^{36}$; CRT gives arbitrarily large positive starts in that class with any prescribed residue at 19. These finite statements measure one block of a trajectory. They do not assert a positive-integer periodic orbit or unquotiented geometric closure.

## What the contraction measures

Let $U$ be uniform measure on $\mathbb F_{19}$, and sample a word uniformly in a fixed $k$ slice. Its arithmetic translation law is exactly

$$
\mu_k=U+\eta_k(\delta_0-U),\qquad
\eta_k=(-1)^k/\binom{18}{k}.
$$

As a convolution channel it has eigenvalue 1 on constants and $\eta_k$ on all 18 nontrivial Fourier modes. In the Fisher metric at $U$, the squared norm $\sum_y(\mu_k(y)-U(y))^2/U(y)$ is exactly $18\eta_k^2$. Independent concatenation of balanced blocks with specified $k_i$ multiplies the coefficients: the new arithmetic law is $U+(\prod_i\eta_{k_i})(\delta_0-U)$. Thus $r$ independently sampled closed geometric blocks contract every nonconstant arithmetic mode by exactly $(-1/31\,824)^r$. The geometric endpoint and the number of odd letters are fixed throughout. At $k=0$ or $18$ the arithmetic translation is deterministic, so a statement uniform over geometric endpoints cannot claim strict contraction for every block.

The prime late-area objective integrates a positive deficit over **time cuts**. In particular, put total mass $Z$ in a band of length $Z$ and give every receipt the same conditional label law $\mu_{11}^{*r}$. Receiving it all at the end of the band against unit-rate demand costs $Z^2/2$ for every $r$, even as every nonconstant residue component tends to zero. The surviving mode is constant in the arithmetic labels and carries the whole temporal deficit. To use an analogous contraction for primes one would need estimates on actual receipt masses at the temporal cuts, including that constant-label component. Uniformity of the fork word law supplies no such estimate for $\Lambda(n)(1-(n/d))1_{n\equiv1\bmod q}$. [Precise dyadic transport target](../grh_vitali_late_transport_atlas_20261208/README.md)

**Reproduction.** Run `python3 forks.py` in this directory. Its universe is all two-generator products through exact length 25, and all $2^{18}$ block-choice words of length 36 counted with multiplicity by dynamic programming. The affine group proof and the Fourier formula hold independently of the enumeration.
