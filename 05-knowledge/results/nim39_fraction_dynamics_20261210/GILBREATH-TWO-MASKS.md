# Two unrestricted Sierpiński masks on one Gilbreath winner

**PROVED using the prime-sign estimates linked below.** The unconditional part of [the paid Nim bound](GILBREATH-EIGHT-NIM.md) holds after deleting **any two dates**, including the two most expensive ones. This removes a possible concentration of the obstruction in a pair of arbitrarily complicated dates. More precisely, let $q_i$ be the odd primes starting at $3$ and $A(t,i)$ the $t$-fold adjacent absolute difference of the consecutive half-gaps. At a first failure $A(n,0)>1$ follow its larger parents and denote their heights by $H_j$ in rows $j=0,\ldots,n$. Set $m_j=H_{j-1}-H_j$ and let $s$ be the last earlier wall one. Fix $0<\alpha<1$ and let $D$ be the least power of two at least $n^\alpha$. Write $w(k)$ for the number of runs of ones in the binary expansion of $k$, including $w(0)=0$.

If every stretch of consecutive odd heights through row $s$ has length at most $n^\alpha$, then
$$
 \min_{|E|\le 2}
 \sum_{\substack{1\le j\le s+1,\ m_j\text{ odd}\\j\notin E}}
             w(\lfloor j/D\rfloor)\longrightarrow\infty
$$
as $n$ tends to infinity along such failures. In particular at least **three** real odd payments at dates $j\ge D$ are necessary eventually. The same conclusion holds for the parity-only variant on every prime prefix in the linked theorem, counting its formal last payment.

The proof concerns how a translated Sierpiński gasket can conceal its own successive scales. One mask supplies long intervals on which the other is exposed. The first interval controls the fluctuations of two low words. Two more give **different** mixture weights for those same words. No fixed pair of means can cancel at both weights unless both means vanish, which would itself contradict prime-sign oscillation.

## A local two-mask exclusion

Let $\beta$ be the supremum of real parts of nontrivial zeros of $L(s,\chi_4)$. The attained case of the winner theorem already follows with any fixed number of deleted dates from [the rank argument](GILBREATH-EIGHT-NIM.md). Work now in the unattained case, so $\beta>1/2$, allowing $\beta=1$. Write $S(j)=\sum_{0\le i<j}\chi_4(q_i)$.

Use the following three consequences of the [local sign obstruction](GILBREATH-ODD-WALL-CLOCK.md#the-prime-sign-obstruction) and [the two profile facts](GILBREATH-AUTOMATIC-PATHS.md#unattained-edge-forbids-a-compact-nonconstant-profile).

* On intervals of length $\gg T$ in $[T,4T]$, there is no exact sign period at most $T^{1-\epsilon}$ for fixed $\epsilon>0$ and all large $T$.
* On these intervals the oscillation of $S$ is $T^{\beta+o(1)}$. The lower bound uses the same contained shrinking window as in the first profile fact, or the [affine obstruction (2)](../../../research/gilbreath-rule90-local-spectral-obstruction.md). The prefix upper bound is uniform through $4T$.
* On no fixed open interval inside $(1,3)$ can $(S(\lfloor Tt\rfloor)-b_T)/A_T$ converge locally uniformly to a continuous nonconstant function along any subsequence with $A_T=T^{\beta+o(1)}>0$.

Fix $0<a<b$, with $X\to\infty$. Let $d$ be any dyadic integer at most $X^a$. Take two Lucas tests
$$
 A(i)=P_M(i-c),\qquad B(i)=P_L(i-e),\qquad
 P_m(x)=[(x\mathbin{\&}m)=m]
$$
for any orders $M,L\ge0$ and integer shifts, where only the required low digits of signed arguments are read. In mask language each set bit $H$ of the order, indexed by its value $H=2^k$, requires the upper half of a period $2H$ in the shifted coordinate. Let $F_r$ be arbitrary functions from two bits to a sign for each residue $r\bmod d$.

**Claim.** The representation
$$
                \chi_4(q_i)=F_{i\bmod d}(A(i),B(i))
                      \qquad(X^a\le i\le X^b)                   \tag{1}
$$
is impossible for all sufficiently large $X$, uniformly over all the choices. This even allows arbitrary interaction between the two tests.

### Each mask must carry bits in every internal power band

Suppose (1) holds on a sequence. A single test plus a low periodic word cannot suffice on any fixed internal band. Indeed if that test has a bit $H$ strictly inside the band with fixed exponent margins, its zero half contains $H$ consecutive sites in $[H,4H]$, leaving only the low word. Otherwise, take a smaller fixed band $[X^u,X^v]$ without bits. All lower bits have common dyadic period at most $2X^u$. All higher bits can change only on one translated grid of spacing at least $X^v$. On $[T,4T]$ for $T=X^{(u+v)/2}$ there is at most one such change, leaving a prohibited periodic interval. This proof works for any low period bounded by a fixed power below the band under consideration.

If $A$ has no bit in $[X^u,X^v]$ with $a<u<v<b$, the same low/high splitting absorbs its low tests into a word of period at most $2X^u$. Its high tests change at most once in the entire middle half of the band in logarithmic coordinates. Pass to a fixed internal subband avoiding that change along a subsequence, contradicting the one-test result for $B$. Interchanging the masks proves the assertion.

### Exposing a periodic mixture

Pick three bits $H_0,H_1,H_2$ of $A$ in three fixed disjoint internal power bands in increasing order, with positive exponent gaps. There is a bit of $B$ in each intervening fixed gap. For any of the three $H$, take $H$ consecutive sites in $[H,4H]$ on which $A=0$.

No required bit of $B$ in $[\epsilon H,H/8]$ can occur for any fixed $\epsilon>0$ eventually. Its zero half would fit there and expose the low word alone over $\gg H$ sites. Consequently the bits of $B$ below $H/8$ have common dyadic period $P=o(H)$, taking $P$ to be the maximum of $d$ and twice their largest bit, or $d$ if none. The remaining high tests change at $O(1)$ grid points. On a subinterval $I_H$ of length $\gg H$ they are constant and necessarily all pass, again by the period exclusion.

Absorb the bits below $d$ of $B$ into the sign table once for all three intervals. Partition ranks into $d$-blocks at $i=e+td$ with integer $t$. On $I_H$ the signs are repetitions of two fixed length-$d$ words $U$ and $V$. For $d\le H'<H/8$ each required bit $H'$ of $B$ tests bit $H'/d$ in $t$. All these tests passing selects $V$, and any failure selects $U$. The resulting word has period $P$ and the fraction of $V$-blocks is
$$
                p_H=2^{-s_H},\quad
                s_H=\#\{H'\text{ required by }B:d\le H'<H/8\}.
$$
In particular $s_{H_1}<s_{H_2}$. Both words occur completely in $I_{H_0}$, since $P=o(H_0)$ and at least one tested bit above $d$ occurs below $H_0/8$ by the preceding band argument. Every subword sum inside either $U$ or $V$ therefore has magnitude at most $E=H_0^{\beta+o(1)}$.

### The two weights cannot both cancel

Let $u,v$ denote the means of $U,V$. For every integer subinterval $J$ of $I_H$,
$$
 \sum_{i\in J}\chi_4(q_i)
    =\lambda_H |J|+O(E+|v-u|p_H P),
       \qquad \lambda_H=u+(v-u)p_H .                            \tag{2}
$$
Indeed the two unfinished $d$-blocks cost $O(E)$ including their predicted terms, since $d|\lambda_H|\le E$. Among whole blocks, the discrepancy in the number of $V$ labels from their expected count is at most the total $p_HP/d$ in one full period.

For one of $H_1,H_2$ we have $|\lambda_H|\ge |v-u|p_H/3$, since the two positive weights differ by at least a factor two. This follows by subtracting the two slopes and using the triangle inequality. The oscillation lower bound and (2) now imply
$$
             |\lambda_H|H=H^{\beta+o(1)} .
$$
Indeed $E$ is power smaller, $P=o(H)$, and the upper bound follows by using all of $I_H$ in (2). Thus after normalization by $|\lambda_H|H$ every subinterval sum differs from the signed length divided by $H$ by $o(1)$ uniformly. Pass to a subsequence fixing the slope sign and converging scaled interval endpoints. Any fixed interior interval gives a nonconstant affine limit after subtracting the value of $S$ at a fixed relative rank. Rescale $H$ by a fixed positive constant if needed to place that interval in $(1,3)$. This contradicts the third profile fact and proves (1) impossible.

## From masks back to payments

Suppose the displayed Nim cost stays bounded for two discarded dates. The [common-origin expansion and high-bit factorization](GILBREATH-EIGHT-NIM.md#the-high-bits-cost-at-most-three-times-the-exit-weight) express the prime signs by a low word of period $D$, a bounded number of translated run indicators, and **one unrestricted translated mask for each discarded date**. For an odd interval ending just before $j$, its orders after division by $D$ meet at most the two quotients $Q=\lfloor j/D\rfloor$ and $Q-1$. They share the mask with quotient $Q\mathbin{\&}(Q-1)$, and the two remaining tests use at most one run each. An absent term can use the constant test.

A run indicator has two boundaries per dyadic period. Mark each period and both boundary representatives in the first period on the logarithmic rank axis, omitting zero. Pass to a fixed positive-width power band strictly between $n^\alpha$ and $n$ avoiding all marks along a subsequence. Above-band periods have no boundary there, and below-band periods divide one common dyadic period at most the band's lower endpoint. The surviving description is (1) with $X=n$, which is impossible.

**Boundary.** The useful Sierpiński datum is the fraction of activated low blocks at a chosen scale. The weight $2^{-s}$ counts a subcube and survives arbitrary translations. The common low words control unfinished blocks even if $d$ exceeds the expected size of the prime oscillation. A third unrestricted mask would leave intersections of translated subcubes on the exposed intervals, for which the single weight calculation need not hold. The result still permits a long odd plateau with many turns beside zero. It does not prove Gilbreath.
