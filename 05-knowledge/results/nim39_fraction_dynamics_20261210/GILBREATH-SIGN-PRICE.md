# What one wrong terminal sign can change, at every binary scale

**PROVED.** Write $q_0=3,q_1=5,\ldots$ for the consecutive odd primes and $f_i=(q_i-1)/2\bmod2$. For any $n$ with even half-gap wall value $W_n$ let $s$ be the last earlier **odd** wall date, $D=s+1$, $a=n-s$. This does not assume earlier wall safety. Retain only the ordered bins on vertices $a,\ldots,n+1$. For **any** reconstruction $6K_i-1+2\widehat z_i$ define $E$ to be the Hamming error in those $D+1$ orientations. Its mod-four bits $\widehat f_i=(K_i-1+\widehat z_i)\bmod2$ have exactly the same errors.

Write $P_d(x)=\binom xd\bmod2$ on the integer line, $\Delta=1+\mathrm{shift}$ over the binary field, and $c_d=\Delta^d\widehat f_a$. Take any dyadic $L\le n+2$ tending to infinity and any dyadic $P\le L^{1-\delta}$ for fixed $0<\delta<1$. Set $h_L(d)=\operatorname{popcount}(d\bmod L)$. Uniformly over **all** reconstructions,
$$
 E\,2^{-h_L(D)}+\sum_{d=P}^D c_d\,2^{-h_L(d)}
       \ \ge\ L^{\beta-1-o(1)} ,                                      \tag{1}
$$
where $\beta\ge1/2$ is the supremum of real parts of the nontrivial zeros for $\chi_4$. Interpret the right hand side with any fixed exponent loss $\epsilon>0$ for all sufficiently large $L$. No choice of entrance depth is needed. Here $k$ denotes the date of entry into the last odd plateau for a candidate with such a path. When $P>k$, the sum uses only the driver from the entrance at $k$ onwards, including the final order. These are parities of integer differences, not automatically payments. The weight measures binary **ones**, distinct from the number of one-runs used for Nim dates.

## Proof by splitting the two sublattices

A binary Newton polynomial of order at most $D$ is a linear combination of $P_0,\ldots,P_D$. Consecutive $D+1$ samples determine it by triangular inversion and translation. For the cardinal polynomial $C_{D,j}$ with samples $\mathbf1_{x=j}$ on $0\le x\le D$ one has the sharp bound on **every** interval $I$ of dyadic length $L$
$$
      |\{x\in I:C_{D,j}(x)=1\}|\ \le\ L\,2^{-h_L(D)}.              \tag{2}
$$
Start at $L=1$. Split the polynomial into samples on $2y$ and $2y+1$, both intervals of length $L/2$. Lucas gives the following recursion.

* If $D=2d+1$, each restriction has degree at most $d$ and $d+1$ specified samples. One is zero, the other cardinal. This gives (2) since the low bit of $D$ is one.
* If $D=2d$, the restrictions have degree at most $d$ with equal top coefficient. For even $j$ the even part is cardinal of degree at most $d$ and the odd part has its first $d$ samples zero. It is zero or $P_d$. Both obey the induction bound at $d$. This includes $D=0$.
* For $D=2d$ and odd $j$ the even part vanishes, so the odd part has degree at most $d-1$ and is cardinal there. Since $h_{L/2}(d)\le h_{L/2}(d-1)+1$, using one half suffices.

Equality occurs for $j=D$ on $[0,L)$ when $D<L$, since $C_{D,D}=P_D$. At larger $D$ one can take an aligned length-$L$ block with all required high bits set. This proof avoids any restriction on the low bits of the sample index or alignment.

As in the [backwards panel argument](GILBREATH-ALL-ENTRANCES.md), $f$ is a polynomial of degree at most $D$ through $n+1$. Each change to its terminal samples costs at most (2) hits in the first $L$ places of the extension. In the reconstructed polynomial $\sum c_dP_d(i-a)$ the terms below $P$ are $P$-periodic. Each higher term hits at most $L2^{-h_L(d)}$ positions there by Lucas. On the other hand the prime word on this prefix has distance at least $L^{\beta-o(1)}$ from every such periodic word by the [short-window estimate for $\beta>1/2$](GILBREATH-LOG-MISMATCH.md) and the [attained-edge sign estimate for $\beta=1/2$](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md). Take a contained prime-value window starting at a small fixed multiple of $L\log L$ and allow a smaller $\delta$. Dividing by $L$ proves (1).

For example suppose $0<2\epsilon<\beta$, $h_L(D)$ and every active high weight are at least $(1-\beta+2\epsilon)\log_2 L$, and there are at most $L^\epsilon$ active high orders. Then the reconstructed terminal word itself has at least $L^{2\epsilon-o(1)}$ disagreements. A single low-weight driver mask can spoil this inference. The next result tracks the directions that change these masks.

## Exactly which changes of direction are visible

Use the [path interpolation formula](GILBREATH-PATH-BLOCKS.md). For $j=n,\ldots,1$, the incoming direction $d_j=1$ deletes the right endpoint in backwards time. Set $d_{n+1}=0$, $v_n=n$, $v_{j-1}=v_j-d_j$. Prescribe arbitrary height bits $h_j$ for $0\le j\le n$. Equivalently prescribe $h_n$ and all payment bits $p'_j=h_{j-1}+h_j$. Up to an additive constant the predicted sign word on $0\le i\le n$ is
$$
       F_d(i)=\sum_{j=1}^n [p'_j+(d_j+d_{j+1})h_j] P_j(v_j-i).
$$
For any other directions with endpoints $v'_j$ at the same dates and the same payment data, **PROVED**, modulo a constant word,
$$
 F_d(i)+F_{d'}(i)=\sum_{j=0}^{n-1}h_{j+1}
              [P_{j+2}(v_j+1-i)+P_{j+2}(v'_j+1-i)].               \tag{3}
$$
In fact the height coordinates give a shorter proof on all $n+2$ prime vertices. Up to a constant the word is
$$
      h_0P_1(-i)+\sum_{j=1}^n h_j P_{j+1}(v_{j-1}+1-i).           \tag{3a}
$$
On the vertices of the selected cell of row $j-1$, the upper argument of the $j$th mask ranges from zero to $j$. The mask vanishes there. It takes value one on **either** next exposed vertex, since its argument is $-1$ or $j+1$. Earlier terms have difference of order $j+1$ equal to zero. Thus the new term prescribes exactly the requested height parity and leaves every prior one unchanged. The initial two vertices have difference $h_0$. This proves (3a) by interpolation, and subtraction gives (3). In particular a swap $d_jd_{j+1}=01\to10$ changes just one endpoint. Its price is the single translated mask $h_{j+1}P_{j+1}(v_{j-1}+1-i)$ by Pascal. The case $j=0$ in (3) accounts for a flip of the first direction.

Changing the intermediate endpoint just before an **even** height is invisible under this comparison. For a dyadic $L>n+1$ define
$$
 \mathcal C(d,d')=L\!\!\!\sum_{\substack{0\le j<n,\ v_j\ne v'_j\\h_{j+1}=1}}
     \min\!\left\{|v_j-v'_j|2^{-\mathrm{wt}(j+1)},
                              2^{1-\mathrm{wt}(j+2)}\right\},       \tag{4}
$$
where $\mathrm{wt}$ counts ones. After choosing the constant, at most $\mathcal C$ signs differ. Use Pascal for each unit displacement or count the two endpoint masks directly. Each mask occupies precisely its Lucas fraction on the extended length-$L$ interval. This is a cost **upper** bound, allowing cancellations among moves. The [checker](gilbreath_swap_masks.py), run with **python3 -B gilbreath_swap_masks.py**, tests (3) for all 599,184 choices of length $1\le n\le6$, height bits and ordered pairs of direction words. It also tests (2) through $D=127$ at every alignment modulo 128 for $L=1,2,\ldots,128$ dyadic, and tests (3a) on the entire vertex set in the same path enumeration.

## Uniform price of a policy across all entrances

**PROVED using the analytic inputs below.** Fix a binary direction policy $e(j)$ for which both $e$ and the graph of $\phi(j)=\sum_{t=1}^j e(t)$ are recognized synchronously on binary digits with leading zeros. Examples include a constant and Thue–Morse. Fix any $0<\gamma<1$ and write $\mathcal C_\gamma$ for (4) with **only** $j\ge\lfloor n^\gamma\rfloor$ retained. Fix a bound $K$ on the number of binary one-runs of $D=s+1$. No bound on the digit complexity of $k$ is imposed. If $\beta$ is attained one may omit $K$.

Test **any** of the [six-origin core and strip reconstructions through four](GILBREATH-THREE-SEEDS.md) on the fixed terminal bins, with the further necessary condition that the reconstructed word supports the parities of the selected path up through row $s$. Thus $2\le k\le s$, the incoming four has a core of $k$ gaps with $b$ of period four, and the path has height bits one throughout $k,\ldots,s$. On this terminal cone prescribe any directions $d$ witnessing those parities. Extend them to the whole prefix with $d_j=0$ after $s$ so the interval at $s$ is the rightmost one. Take $d'$ obtained by replacing $d_j$ just on $k<j\le s$ by $e(j)$, with the **same** height bits, zero after $s$. Take $L$ the least dyadic integer $\ge n+2$. Then uniformly over $k$, core location, permitted seeds and all the other directions,
$$
             E L2^{-\mathrm{wt}(D)}+\mathcal C_\gamma(d,d')
                           \ \ge\ n^{\beta-o(1)}.                 \tag{5}
$$
Here and below the asymptotic inequality means at least $n^{\beta-\epsilon}$ for each fixed $\epsilon>0$ and sufficiently large $n$. For an exact policy this forces a disagreement at **every** depth choice, with $E\ge 2^{\mathrm{wt}(D)} n^{\beta-1-o(1)}$. Even if the latter expression tends to zero the integer $E$ cannot vanish. For exact signs, (5) requires a large displacement cost. It cannot be counted as a payment without an extra argument.

### Large cores

Given $\epsilon>0$, fix $7/12<\tau<\alpha<1$ sufficiently near one that $\alpha>\gamma$ and $\alpha\tau>\beta-\epsilon/2$. If $k>n^\alpha$ take $[X,X+X^\tau]$ starting at the prime in the middle of the core. Then $X\gg n^\alpha$ by minimum spacing and $X\ll n\log n$ by the prime number theorem, so this interval fits by spacing and $\tau<\alpha$. It suffices to get $E\ge X^{\tau-o(1)}$.

Use the [consecutive packet proof](../../../research/gilbreath-orientation-prime-packets.md) with fixed slope 60 and residues 7 and 37 separately, obtaining $X^{\tau-o(1)}$ disjoint packets in **each** residue, of length at least five. For clarity the substitutions in that proof are $x=\lceil X/60\rceil$, $H=\lfloor X^\tau/240\rfloor$, $b_i=60p_i'+c$ for $c=7,37$. Both residues are units, the prime divisors of the slope are unchanged, and the progression modulus $60q$ stays within the same exponent allowance. The normalization is $\varphi(60q)/\varphi(60)$. The size, admissibility and consecutive clause of [Maynard, Theorem 3.1](https://compositio.nl/Content/prize2018_maynard.pdf#page=4) and the disjoint extraction therefore apply with precisely the same exponents. Both classes give constant $f$ packets and their values are opposite. If the proposed $b$ is nonzero and four-periodic, each packet forces an error. If it is zero, one of the two families does. This proves the required bound without a direction restriction for large cores.

### Small cores

The extension of the candidate by its last $D+1$ samples is exactly the polynomial (3a) with height bits zero after $s$, up to a constant. Indeed it has degree at most $D$ and the same values on those samples. Hence on the prefix $0,\ldots,n$ its error is at most $EL2^{-\mathrm{wt}(D)}$ by (2). Pass to the policy only in terms of (3a) indexed by $j+1$ with $j\ge\lfloor n^\gamma\rfloor$. This costs at most $\mathcal C_\gamma$ by the same two mask bounds as in (4). All omitted displacements leave terms of order at most $\lfloor n^\gamma\rfloor+1$. It suffices to lower-bound the error of this policy word with arbitrary low-order background.

When $k\le n^\alpha$ all heights after $n^\alpha$ are one up to $s$ and zero afterwards. On $k<j\le s$ the new endpoints are $n-\phi(s)+\phi(j)$. The formula in [the automatic path theorem](GILBREATH-AUTOMATIC-PATHS.md#why-the-paid-dates-give-a-stationary-substitution) therefore applies with a single late date $D$ and an arbitrary low-order background. Equivalently extend (3a) downwards using the policy, absorbing through order $\lfloor n^\alpha\rfloor+1$ into a periodic background with power-of-two period $O(n^\alpha)$. The only parameter besides the translation is $s=D-1$ with at most $K+1$ runs. If $s\le n^\alpha$ use the periodic estimate directly.

Here is why the analytic contradiction used there is robust with the claimed exponent. Suppose total prefix error is at most $n^{\beta-\epsilon}$ along a subsequence. Use a fixed power band $n^a\le B\le n^b$ with $\alpha<a<b<1$ and $a\beta>\beta-\epsilon/2$.

* At an attained edge the policy has boundedly many possible aligned words at each dyadic width in the band, regardless of the parameter digits. The [separated prime rows](GILBREATH-RANK-BANDS.md) require more distinct words even after $n^{\beta-\epsilon}=o(B^\beta(\log B)^{\beta-1})$ substitutions.
* At an unattained edge apply [the stationary substitution argument](GILBREATH-AUTOMATIC-PATHS.md#a-stationary-substitution-forces-just-such-a-profile) in this band. Its inputs about actual primes are the oscillation $B^{\beta+o(1)}$ of cumulative signs on each selected block and the impossibility of a nonconstant continuous limiting profile at that normalization. Both transfer to the predicted blocks. The difference of any interval sums is at most $2n^{\beta-\epsilon}$, a power saving against $B^\beta$ simultaneously throughout the band. In particular this transfers the outer descendant bounds and the inner oscillation lower bound. The same recurrence on the **predicted** words yields a nonconstant continuous subsequential profile. Returning to the true words changes the normalized profiles by $o(1)$ uniformly, a contradiction.

This proves (5). The bound covers arbitrary early payments and arbitrary digit patterns of the entrance time. The remaining case includes directions that move enough endpoints at odd heights while paying nothing on most steps. The [positive lifts](GILBREATH-ORIENTATION-LIFT.md) illustrate why a parity argument alone need not exclude that behavior.
