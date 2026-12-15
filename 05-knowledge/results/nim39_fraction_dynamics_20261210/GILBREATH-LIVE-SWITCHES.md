# Logarithmic loss on winners that stay at three

**PROVED using the repository's [prime-sign Hamming bound, including its suffix version](../../../research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md).** There are ranges where the prime signs force many actual winners to incur logarithmically many positive payments, even if the winners have different starting heights and arbitrary shared ancestors. We use two different binary counts. The Pascal support pays for getting **to** a prescribed later row. The [exit packing theorem](GILBREATH-EXIT-PACKING.md) bounds how many cheap paths can feed it.

Take odd primes $p_0=3,p_1=5,\dots$, half-gaps $g_i=(p_{i+1}-p_i)/2$, $A(T,i)=(D^Tg)_i$. Let $q=T+2$ and $P$ be the smallest power of two at least $q$. Let $s$ be an integer in $[0,P-q]$ and define
$$
                  K_s=(s+1)\,2^{\operatorname{popcount}(P-q-s)} .
$$
Suppose the row at depth $T$ on a column interval is in $\{1,4\}$. Its next row is in $\{0,3\}$. A four-run is called live at $s$ if at least one three **at depth $T+1+s$ inside that triangle** traces by actual winner comparisons to a four in this run. A late three pays zero after the switch since every subsequent row stays in $\{0,3\}$.

### A concrete range on the prime tape

Let $M=\lfloor P^{33/32}\rfloor$. For all sufficiently large $P$, allow any $0\le L\le P^{65/64}$. Assume
$$
              A(T,i)\in\{1,4\}\qquad(L\le i\le M-q).
$$
Uniformly for every $s$ as above with $K_s\le P^{1/4}$, at least
$$
                         \gg P^{7/32}
$$
different live runs have the following property. **Every four in the run** has paid positively more than $\lfloor\log_2(T+1)\rfloor/64$ times by row $T$. Each live run therefore supplies a genuine winner paying a further one to become three and retaining three through all $s$ subsequent comparisons. No height cap or equidistribution assumption is used. The claim is an implication for a putative long base, with no assertion that such bases actually occur.

* At $s=0$ the mask condition is $\operatorname{popcount}(T+1)\ge\tfrac34\log_2 P$ because $P-q$ is the binary complement of $T+1$ below $P$.
* For $P-P^{1/4}+1\le T+2\le P$, take $s=P-T-2$. The costly winners genuinely persist up to **row $P-1$**, potentially a further polynomial number of steps. A fixed dyadic row $P-1$ is read by direct comparison of two prime labels.
* The conclusion also holds for a translated base if just its **parities** on the indicated interval are a copy of these row-$T$ prime parities. This includes the [last odd stage translation](GILBREATH-TRANSLATED-STAGE.md) when the translated interval contains this range and the original base has the two specified heights. Trace the actual paths in the original triangle.

### A finite inequality that keeps winner ancestry separate

Take any consecutive $m$ binary labels $f$, their adjacent XOR as gap parity, and actual nonnegative gap values with that parity. Write $\Delta=1+S$ over $\mathbb F_2$. Assume $m>P$ and that the entire row $T$ on this block is in $\{1,4\}$. Let $D_P$ count mismatches $f_i\ne f_{i+P}$ on the block, and $R_s$ count live runs. Then
$$
                          D_P\le 2K_s R_s .                            \tag{1}
$$
Indeed $\Delta^{q+s} f$ indicates the threes at time $T+1+s$. Applying $\Delta^{P-q-s}$ gives $\Delta^P f=(1+S^P)f$. Each input contributes in at most $2^{\operatorname{popcount}(P-q-s)}$ positions by the binary submask rule. Cancellation can only reduce the count.

Each actual three at time $T+1+s$ has a unique larger parent at every step. In reverse it reaches one of at most two initial switches bordering its own four-run. Each such switch can supply positions in a spatial interval of length $s+1$. This proves (1). A contributing Pascal term need not be the winner. Assigning the corresponding submask to an actual parent path would give an unjustified extra saving.

Put $n=\lfloor\log_2(T+1)\rfloor$. By (2) of [exit packing](GILBREATH-EXIT-PACKING.md) the number of runs with **any** four paying at most $k$ times is bounded by
$$
                \left\lceil\frac{m-q+1}{2^n}\right\rceil
                         \sum_{j=0}^k14^j\binom nj .                  \tag{2}
$$
Select one cheap four in each such run and apply the short-interval bound to the final $2^n-1$ steps on each piece. In particular subtracting (2) from $D_P/(2K_s)$ lower bounds the live runs without any cheap four. Both (1) and (2) hold if we use binary labels from one tape to witness the base parities of another. Only agreement of $\Delta^{T+1}f$ with the latter base parities is needed.

### Prime input and the exponent trade

Use $f_i=(p_i-1)/2\bmod2$. For $A>1$ fixed take the labels on $[L,\lfloor P^A\rfloor)$, $0\le L\le P^\kappa$ for fixed $0\le\kappa<A$. By the inherited suffix result, every $P$-periodic sign template has more than $P^{A\beta-\eta}$ errors there, for each fixed $\eta>0$ at sufficiently large $P$. Here $\beta\ge1/2$ is the supremum of the real parts of the nontrivial zeros of $L(s,\chi_4)$. The first $P$ observed labels repeated periodically have at most $\lceil m/P\rceil D_P$ errors by following the residue chains. Thus (1) with $K_s\le P^\lambda$ gives
$$
                R_s\gg P^{1-A(1-\beta)-\eta-\lambda}.
$$
For $k=\lfloor\alpha n\rfloor$, $0<\alpha<14/15$, (2) costs
$$
             O(P^{A-1+H_2(\alpha)+\alpha\log_2 14}).
$$
Hence the lower exponent survives whenever it strictly exceeds this last exponent. In the displayed prime range take $\eta=1/64$, $A=33/32$, $\kappa=65/64$, $\lambda=1/4$, $\alpha=1/64$. Even at $\beta=1/2$ the lower exponent is $7/32$ while the upper is $0.20685499\ldots$. The strict comparison can be checked by raising the entropy expression to power 64 in base two, reducing to $14\cdot64^{64}<2^{12}63^{63}$.

**Boundary.** These estimates force many *individual* paths, each with a large loss, through the specified strip. If a selected source supplies any of these costly fours, equal total losses transfer to all its fours. The argument leaves open a selected winner coming from another source, a large starting height that can afford the loss, an off-range stage, or survival much farther than $P-1$. In particular it does not establish Gilbreath's conjecture.

### Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_live_switches.py` here. The [checker](gilbreath_live_switches.py) integrates each base parity to a label word. It uses all $\{1,4\}$ bases of lengths 2 through 9 and all $2\le q\le16$ with $m>P$, and 500 seeded length-96 cases with $2\le q\le65$. All $s$ in the finite lemma are checked. Among 50,149 layer tests, 43,357 have nonzero $D_P$ and 14,294 contain a three whose actual initial switch is outside its Pascal support at that depth.
