# Residue swaps inside a prescribed height window

**PROVED.** The [area residue pulses](chan-pak-area-residue-pulses.md) and the [height guards](chan-pak-guarded-height-windows.md) can be imposed simultaneously. The key is to place the swaps **before** the digits that set the height. They change the lower residue by the same amounts as at the end. The unknown baseline must be evaluated with the actual height digits in place.

Fix $m>1$ coprime to six, a residue $z\bmod m$, and put $C=3252$. There is a fixed length $D_m=O(m\log(2m))$. For
$$
         N=2r+k+D_m,\qquad r\ge1,\quad k\ge0,\qquad
                   C3^{N-1}\le T\le C3^N
$$
**every** four-letter middle $w$ of length $k$ extends, unchanged and at the same positions, to two strong tournaments on $N+11$ vertices differing in the same four arcs of the [eight-vertex block](chan-pak-eight-vertex-area.md). Their ordinary counts satisfy
$$
 \boxed{ H,\quad H+2(1-\mathcal A(w)),\qquad
      H\equiv z\bmod m,\qquad |H-T|\le11562\cdot 2^r3^{N-r} . }     \tag{1}
$$
In particular take a balanced middle for an exact successor. For an arbitrary input one can balance it at this very length by the [single prefix complement](chan-pak-area-residue-pulses.md#zero-extra-sites-for-a-marked-repair), keeping the first row and order, recording the cut to invert. For a nonzero area (1) intentionally preserves the signed gain.

With $m\log(2m)=o(\log T)$, take $k=0$ or 1 according to parity. Every sufficiently large target has an exact successor pair with lower count in the prescribed class at distance at most
$$
               T^{\log_3\sqrt6+o(1)} .                            \tag{2}
$$
At fixed $m$ the estimate is $O_m(T^{\log_3\sqrt6})$. For fixed $m$ and arbitrary $k$, even with a prescribed first row of the middle there are $\gg_m 2^{k/4}/\sqrt{k+1}$ distinct lower integers in (1) for gain two. This result concerns the four-contact pair. Other [binary windows](chan-pak-seven-unrestricted-cube-root.md) have finer precision with different boards.

## The unaffected swap increment

Use $Z=M_0$, $F$ and the [phase matrices](chan-pak-area-residue-pulses.md#1-three-long-zero-transitions) of the lower board. Take $L\ge6$ a common multiple of the orders of 2 and 3 modulo $m$, large enough for the phases used. All three nonzero modes are units. Let $E$ project onto them. A phase-$i$ block is $2L$ zeros with the letter after the initial $L+i$ zeros changed to 1. Its matrix is $E+T_1(i)$ modulo $m$.

Place any list of these blocks, then a tail $t$ over $0,1$ whose length is a positive multiple of $L$. In a pair of phases $j,0$ reversing them changes the product by
$$
                     K_j=T_1(0)T_1(j)-T_1(j)T_1(0).
$$
The other blocks act as $E$ in this increment by the three-contact vanishing law. In the tail expand $M_1=Z+(M_1-Z)$. Every term with a changed site vanishes after $K_j$. Indeed each nonzero difference already requires a test of the second apex bit at that site. A completed path has at most two such tests, the start after that apex and the end before it. More formally, expand the two phase factors into products of ordinary zero powers with a single difference each, by the cited interpolation. For any basis state and ordinary continuation to $F$, every slot assignment tests the second bit at most twice. Its third mixed difference is zero regardless of the spacings, including adjacent sites in $t$. Only the all-zero term survives and $Z^{|t|}=E$ modulo $m$. Consequently
$$
                       K_j M_t F=K_j F\pmod m .                   \tag{3}
$$
The entire baseline need not be preserved. Multiple swaps add since any cross term already uses four differences. This is why control of the height can follow the residue list.

## Two implementations

Choose the last $r$ sites over $0,1$ by the [ternary address algorithm](chan-pak-guarded-height-windows.md#a-ternary-address-with-binary-choices), using $C=3252$. Put $t_0=(-r)\bmod L$ in $[0,L-1]$. The complete chain after the block's initial zero has the form
$$
   0^{r+1}\ w\ 0^{L-t_0}\ \text{preparation}\quad
   \text{swap list}\ 0^{t_0}\ \text{address}.
$$
Thus the padded tail has the required length. The word begins and ends in zero and all new pieces have zero area with zero separators. The [alternating endpoint formula (1)](chan-pak-alternating-endpoints.md#an-alternating-endpoint-matrix) needs only one final zero. In particular the strong connectivity proof still applies.

**Direct method.** Take the [direct preparation](chan-pak-area-residue-pulses.md#4-direct-construction) through the final two zeros of the binary field and switches. Its length is $12+\operatorname{bitlength}(m_0)$, with $m_0$ the part of $m$ coprime to 35. On its output row use the readings $P,R,h=105$ of that construction. Reserve $m$ phase pairs of each of the two types $j=1,2$. The available increments are
$$
     C_1=11P/9-3(h-R)/4,\qquad C_2=85P/27-15(h-R)/8 .
$$
Their joint gcd with $m$ is one by the preparation theorem. Evaluate the unswapped count including the padded tail. Choose the two numbers of reversals from zero through $m-1$ to reach $z$ from that residue using (3). This version takes $D_m=1+L+12+\operatorname{bitlength}(m_0)+8Lm$.

**Shorter method.** Use section 5 of [the polynomial filters](chan-pak-area-residue-pulses.md#5-compression-by-two-polynomials), omitting the parts for powers of two and three. Here are the details needed for tail compatibility. Choose $L=O(m)$ large enough for $O(\log(2m))$ phases by taking a sufficiently large multiple of the common period. Use the field for $P$ followed by five optional phase-zero blocks of letter 2. By that construction the field can keep $P$ a unit at the primes of $m_0$ for all six possible counts, and $P$ is always a unit at 5 and 7. Changing the count by three if necessary makes $D=105-R-2P$ a unit at 5. The field and these optional blocks occur **before** the swap list.

Split $m=m_1m_2$ with $m_2$ supported precisely on the prime powers of $m$ whose primes divide $D$. Modulo $m_1$ the first filter gives $-6D\,2^j$, permitting binary correction of any baseline. On $m_2$ the second gives $(5P/6)(3/2)^j$, with unit leading factor. The signed digits from section 5 correct the residual error there requiring the scalar digit sum to vanish modulo $m_1$. All these operations are signed sums of the same swaps. By (3) the filters are unchanged with the new baseline. The number of reserved pairs is $O(\log(2m))$ independent of the incoming row and of the baseline, proving the stated length bound.

## Height, distinctness and the remaining gap

The lower row after the initial zero has total mass 8310 and mass 3252 with both later slots started. The [active-slot estimate](chan-pak-guarded-height-windows.md#a-ternary-address-with-binary-choices) uses only the first $r$ zeros and the last $r$ address letters, irrespective of all interventions between them. It gives (1) with $2C+(8310-C)=11562$. As $N$ increases the target intervals meet exactly. For (2) the unused interior costs $D_m+k=o(N)$ sites.

To check the distinctness claim at fixed $m$, take balanced words with a common first row. Their count is $\gg2^k/\sqrt{k+1}$ by [the skew coefficient formula](chan-pak-area-residue-pulses.md#zero-extra-sites-for-a-marked-repair). There are boundedly many preparations and swap patterns at this $m$. Freeze those and all second bits except every other middle bit on the right half up to the fixed central margin of [the separation proof](chan-pak-guarded-height-windows.md#separating-actual-integer-readings). There are at least $k/4-O_m(1)$ such bits. By averaging some fixation has the claimed number of words remaining. The same separation proof applies since the initial active mass is positive and the last letter is zero. Every one gives a different actual lower count.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_interior_residue_window.py` with SymPy. The [direct checker](../04-computation/experiments/chan_pak_interior_residue_window.py) tests the full integer count on both boards, including the height inequality, at moduli $5,7,11,23,35,61$ with middle $23201$ and normalized target $19/13$ times the lower edge of the band. The largest word uses $N=29422$. It also tests all residues modulo 5, 7 and 11 at three scales with middle $301$. The actual digits, including the remainder of $r$ modulo $L$, enter the baseline.

**OPEN.** The modulus now operates within a common prescribed window. Its allowed size in this proof remains far smaller than the error in (1). Even the shortest reserved list here cannot make the error smaller than one residue spacing. In particular neither a prime $p$ nor its septuple can be prescribed in general by (1).
