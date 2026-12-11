# Two-bit synchronization selects the rational Collatz section

Write $Q$ for the accelerated Collatz parity code and $F(x)=Q((x-2)/9)$. The prior section search finds its affine orbit globally maximal at widths 9–12. The unmarked inverse collision probabilities for two-flip masks $3,5,9,17,\ldots$ select this same rational map at every width. The result identifies the slope $1/9$ and then every binary digit of the inverse intercept 2. Global optimality for unrestricted energy at later widths remains open. [Search and rational continuation](RATIONAL-SECTION.md)

## A sharp single-column extremum over all affine input sections

For an arbitrary $F_{a,b}(x)=Q(ax+b)$ with odd $a\in\mathbb Z_2^\times$, sample the inverse derivative $F_{a,b}^{-1}(W)\oplus F_{a,b}^{-1}(W\oplus s)$ at Haar $W$. Denote its finite-mask probability by $\alpha_s$ and the collision probability of two independent copies by $C_s$. This last quantity is the limit of the squared norm of the finite derivative matrix column $s$: equality of all output bits is the decreasing limit of equality of finite prefixes. Define $r_i\in\{0,1,2,3\}$ by $ar_i+b\equiv i\bmod4$.

**PROVED.** The maximum of $C_3$ over all affine input sections is $1/4$. Precisely, put $t=1/(3a)$. If $t$ is not an ordinary integer then $C_3=\alpha_3=0$. Otherwise $\alpha_3=1/2$ and
$$
 C_3=\frac14 M((t-r_1+r_2)/4),\qquad
 M(0)=1,\quad M(2k)=M(k),\quad
 M(2k+1)=\frac{M(k)+M(k+1)}4,\quad M(-k)=M(k).
$$
Thus $C_3=1/4$ exactly when $t=r_1-r_2$, forcing $a\in\{\pm1/3,\pm1/9\}$. Every other section satisfies $C_3\le1/12$. Among the positive slopes attaining $1/4$, requiring in addition $\alpha_5=1/2$ selects $a=1/9$ and inverse intercept $k=-b/a\equiv2\bmod4$. Here $1/2$ is the maximum possible finite-edit probability at output 5.

To see this, for an output prefix $w$ of length $h$ and weight $g$, the native inverse raw address is $2^h Y/3^g-u_w$, with $Y=Q^{-1}$ of the common high parity tail, again Haar. Here $u_w=\sum_{j=1}^g2^{i_j}/3^j$ for positions $i_1<\cdots<i_g$. At $s=3$ the low words 1 and 2 have $g=1$, yielding ordinary input difference $t$ after affine decoding. The other two words 0 and 3 introduce unequal slopes. Such a branch has no atoms even among infinite difference masks: for $Y' = AY+B$ with $A\ne\pm1$, the event $Y\oplus Y'=D$ prescribes the sum $\sum_i (1-A-2D_i)2^iY_i$ to one constant. Select infinitely many indices whose coefficient valuations strictly increase (both possible leading coefficients have finite valuation); given the other bits, the sum on these selected independent bits is injective. For $A=1$, the same identity fixes every bit $Y_i$ where $D_i=1$, ruling out an infinite $D$. A finite $D$ gives an ordinary integer displacement. These arguments also apply after restricting to a fixed low raw residue by removing the low bits.

For integral $t$, the two orientations of the $1,2$ word pair have the same XOR law and together have probability $1/2$. On these branches the low raw XOR is $r_1\oplus r_2$, and its high tail has law $Z\oplus(Z+c)$ for Haar $Z$ with $c=(t-r_1+r_2)/4$. The law for $-c$ is identical by exchanging endpoints. The squared collision probability $M(c)$ satisfies the displayed recursion: at odd $c=2k+1$ the high addition splits equally into $k,k+1$, whose XOR laws have disjoint parity. In particular $M(1)=1/3$, and induction gives $M(c)\le1/3$ for every nonzero integer $c$. This proves the sharp gap. At $s=5$, the equal-weight possibilities are the pairs $(1,4)$ and $(3,6)$, each with mass $1/4$. The two inverse arithmetic gaps in absolute value are $1/a$ and $5/(9a)$; only integral gaps give finite raw XOR almost surely. The second gap excludes $a=1/3$. At $a=1/9$, demanding $r_1-r_2=3$ is exactly $k\equiv2\bmod4$. Negative slopes are obtained by binary complement on the raw input.

## The unmarked two-flip collisions select the entire 2-adic map

**PROVED.** Among all affine sections $Q(ax+b)$, lexicographically maximize
$$
             (C_3,C_5,C_9,C_{17},\ldots,C_{1+2^{h-1}},\ldots).
$$
The only maximizers are $Q((x-2)/9)$ and its precomposition with raw binary complement, $Q(-(x+3)/9)$. Each entry is an **unmarked** collision probability of complete inverse derivatives; all possible odd counts and all raw masks enter. For $h\ge3$, after the coordinates through $1+2^{h-1}$ have been used, the positive-slope set of maximizers is exactly $a=1/9$, $k=-b/a\equiv2\bmod 2^h$.

For the first two coordinates the preceding extremum leaves positive slopes $1/3,1/9$. At $1/3$ only the $(1,4)$ pair at mask 5 has any atoms, hence $C_5\le(1/4)^2=1/16$. At $1/9$, $k\equiv2\bmod4$ is already forced. Modulo 8 the pair $(1,4)$ gives low raw XOR 1 and absolute high carry 1 at both lifts. The pair $(3,6)$ gives low raw XOR 5 and carry zero at $k=2$, versus carry one at $k=6$. Their separate masses $1/4$ and $M(1)=1/3$ give $C_5(2)=1/12$ and $C_5(6)=1/24$. This uniquely selects the positive slope and its first three inverse-intercept bits.

For each subsequent $h$ compare $k=2$ with $k'=2+N/2$, $N=2^h$, in the column $s=1+N/2$. All distinct same-weight unordered word pairs are specified by their common middle bits. Write $v$ for this length-$(h-2)$ inner word, $l=\mathrm{wt}(v)$. Choose the first word to have its changed one at bit zero and the second at bit $h-1$. Their inverse arithmetic difference is $\Delta=D-3$, where
$$
       D=12u_v+3^{1-l}N/2=(4B_v+N/2)/3^{l-1}.
$$
Indeed the two scaled offsets are $1/3+(2/3)u_v$ and $2u_v+N/(2\cdot3^{l+1})$. A pair contributes atoms precisely when $D$ is an ordinary integer; otherwise its law is diffuse. Unequal weights again have diffuse laws. For $h\ge4$ integral $D$ is divisible by four. Put $j=D/4$ and $\varepsilon=(-1)^{l-1}$. The low raw residues at $k=2$ are represented, before taking residues modulo $N$, by
$$
          R=\varepsilon N/4-2j-1,\qquad R'=\varepsilon N/4-6j+2 .
$$
The first raw residue is $-1-6u_v$ modulo $N$. Substitute $D$ and use $3^{1-l}\equiv\varepsilon\bmod4$ in $\mathbb Z_2$; the second follows by subtracting $\Delta$. Translating both representatives by $N/2$ preserves their low XOR. When their low residues lie in the same half the upper carry does not change. The following classification accounts for every pair in opposite halves.

* At $l=0$ both residues lie in the same half for $h\ge3$ (they are $N-1$ and $N/2+2$ for $h\ge3$). At $l=1$ the explicit middle-bit calculation below gives $h-3$ opposite-half pairs favoring $k=2$ and none opposing when $h\ge4$.
* If $l\ge2$, integrality requires $4B_v+N/2\equiv0\bmod3$. If $i$ is the highest occupied middle position in the original $h$-bit word, this entails $2^{i+1}+2^{h-1}\equiv0\bmod3$; in particular $i\le h-3$. Placing the $l$ ones at the latest positions allowed by this endpoint gives $u_v\le2^{h-3-l}(1-(2/3)^l)$ and hence $D\le 3N/2^{l+1}$.
* At $l=2$, $\varepsilon=-1$ and both displayed signed representatives lie in $[-N,0)$. Thus every opposite-half pair has true upper carry zero, changing to absolute carry one under the alternative. At $l\ge4$, $D\le 3N/32$ places both representatives in the same half, for either sign $\varepsilon$.
* At $l=3$, $\varepsilon=1$, $D\le3N/16$, and $R$ is positive in the lower half. The other representative can wrap only if $D>N/6+4/3$. This is possible for at most **one** middle word. The maximal triple occupies original positions $h-5,h-4,h-3$. In any other permissible triple its earliest bit is at least one position lower and the other positions are no later, reducing $D$ by at least $N/32$ from its upper bound when an alternative exists. The new bound $5N/32$ is below $N/6$. The exceptional opposite-half pair, if present, has absolute carry one at $k=2$ and zero at the competing lift. At $h=4,5$ no such triple qualifies.

All opposite-half pairs therefore interchange carries 0 and 1 under the competing lift. At any fixed opposite-half low XOR $d$, let $n_+(d)$ count pairs that have carry zero at the true intercept and $n_-(d)$ those with carry one there. The high XOR laws at carries zero and one have disjoint supports and squared masses $1,1/3$. Every unordered word pair has mass $2/N$. Thus the difference of the **full** column collision probabilities is
$$
         C_s(2)-C_s(2+N/2)=\frac{8}{3N^2}
                   \sum_d \big[n_+(d)^2-n_-(d)^2\big].
$$
Here $\sum n_+\ge h-3$ and $\sum n_-\le1$. At $h=4$ there is no negative pair; for all $h\ge5$ the positive contribution is strictly larger even if several pairs land in the same bin. Entries in same-half bins are identical in the two lifts. This proves strict selection at every width by induction. For the negative slope, conjugating the input by raw complement preserves every inverse XOR collision, giving exactly the second map displayed in the theorem.

### Exact unmarked advantage of the true lift

For $h\ge7$ the preceding difference has the closed form
$$
   C_{1+2^{h-1}}(2)-C_{1+2^{h-1}}(2+2^{h-1})
       =\frac{8}{3\,4^h}\left(\left\lfloor\frac{h^2}{4}\right\rfloor
                       +\left\lfloor\frac h2\right\rfloor-6\right).
$$
At $h=3,4,5,6$ the integer in parentheses is respectively $1,1,3,7$. Thus the advantage in this specific collision statistic is asymptotic to $(2/3)h^2/4^h$.

Here is the bin count. At $l=2$ let $i<b$ be the original middle positions. Integrality requires and suffices that $b\equiv h-3\pmod2$, $b\le h-3$. The formula $D=N/6+2^{i+1}+2^{b+1}/3$ puts every such pair in opposite halves, with zero actual carry at the true intercept. Thus there are $\sum_{b=h-3,h-5,\ldots\,;\ b\ge2}(b-1)=\lfloor(h-3)^2/4\rfloor$ such pairs. At $l=3$ the top triple has $D=3N/16$ (its integer numerator contains $108\cdot 2^{h-6}$), and $R'=2-N/32$. It gives exactly one opposing pair for $h\ge7$ and none before.

Write $U_1=1$, $U_i=2^{i+2}-3$ for $i\ge2$, and $T_b=(N-2^{b+1})/3$. For the favorable $l=2$ pairs the low raw XOR minus $N/2$ is
$$
  T_b+U_i\quad(i\le b-2\text{ or }i=1),\qquad
  T_b-3\quad(i=b-1\ge2).
$$
Indeed the XOR after dropping its top bit is
$[2^b(2^{h-b}+1)/3+2^i]\oplus[2^b+3\cdot2^i-3]$.
The odd exponent $h-b\ge3$ makes $(2^{h-b}+1)/3$ end in the two binary bits 11. Distributing this XOR for $i\le b-2$, $i=1$ and $i=b-1\ge2$ gives the formulas. The favorable $l=1$ bins below fit the first formula by setting $b=h-1$, $T_{h-1}=0$ and $1\le i\le h-3$.

All bins of the first form are distinct. For $b>b'$ the gap $T_{b'}-T_b$ consists of ones at $b-1,b-3,\ldots,b'+1$, while every positive difference $U_i-U_{i'}$ consists of one run of consecutive binary ones. With two or more ones in the former, equality is impossible. For the single-one case $b'=b-2$, equality requires $i=b-2$, $i'=b-3\ge2$, which violates the first-form restriction at $b'$. Differences against $U_1$ cannot be a single power of two. Within fixed $b$ use strict increase of the $U_i$. Each exceptional $T_b-3$ is exactly $T_{b+2}+U_{b-1}$, including $b+2=h-1$. These are distinct matches, one for each $3\le b\le h-3$ of the required parity, totaling $\lfloor(h-4)/2\rfloor$ when $h\ge4$. There are consequently that many double bins and no higher multiplicities. Together with the $h-3$ favorable $l=1$ pairs and the one possible opposing triple, this yields
$$
   \sum_d(n_+(d)^2-n_-(d)^2)
   =(h-3)+\lfloor(h-3)^2/4\rfloor+2\lfloor(h-4)/2\rfloor
             -\mathbf1_{h\ge7}
$$
for $h\ge4$, as claimed.

### A finite-precision certificate

Write $C_{s,H}(k)$ for the squared inverse derivative column norm of $Q((x-k)/9)$ on $H$ bits. **PROVED.** For $h\ge3$, $s=1+2^{h-1}$ and
$$
         H\ge h+(2h+8)(2h+5),
$$
each intercept with $k\equiv2\bmod2^h$ has strictly larger $C_{s,H}$ than every intercept with $k\equiv2+2^{h-1}\bmod2^h$. This is an upper bound on sufficient precision. At $H=h$ and $H=h+1$ the translation by $2^{h-1}$ of inverse raw addresses is itself binary affine, so these column norms agree there.

Here is uniform control of the tail comparison. Put $m=H-h$. Upon fixing one parity word of width $h$ and its edited word, remove the low $h$ decoded raw bits. If the weights are unequal, their upper raw tails have relation $Z'=AZ+B$ with $A=9$ or $1/9$. In the bit-series proof above the two possible coefficient valuations $v_2(1-A)$ and $v_2(-1-A)$ are 3 and 1. For a prescribed $m$-bit XOR, choose the indices $0,4,8,\ldots\le m-4$. Their coefficients have distinct valuations below $m$, giving conditional probability at most $2^{-\lfloor m/4\rfloor}$ independently of $B$.

If the weights agree, the upper raw tails are related by addition of a rational $c$ of real size at most 9 and odd denominator at most $3^h$. Indeed the difference of the two full raw inputs is $9(u_w-u_v)$ and the two removed representatives belong to $[0,2^h)$. If $c$ is nonintegral it remains nonintegral after removing any further $i$ bits. The resulting rational carry has the same denominator bound: it is $(c+z_i-z'_i)/2^i$ for the two low representatives $z_i,z'_i$, and the numerator is divisible by $2^i$ after multiplication by the odd denominator. Its real size is at most 10. A run of $b$ equal bits would make the numerator a nonzero multiple of $2^b$, hence $b\le\log_2(10\cdot3^h)<2h+4$. Therefore every possible $m$-bit XOR has at least $\lfloor m/(2h+5)\rfloor$ ones. From $c\equiv D-2(Z\mathbin{\mathrm{AND}}D)\bmod2^m$, prescribing $D$ fixes the source bits at each of these ones except possibly bit $m-1$. The conditional probability of any such $D$ is at most $2^{1-\lfloor m/(2h+5)\rfloor}$. For integral $c$, the upper difference is already complete within $m$ bits except on probability at most $9/2^m$, by the boundary crossing of an interval of $2^m$ consecutive integers.

Conditioning the two independent samples on their own word pairs now gives
$$
 0\le C_{s,H}(k)-C_s(k)\le
    2\big(2^{-\lfloor m/4\rfloor}+2^{1-\lfloor m/(2h+5)\rfloor}\big)+18\,2^{-m}.
$$
With at least one diffuse branch, condition on the other sample and use the uniform finite-mask bounds. For two integral branches, a discrepancy between finite and infinite equality requires one unfinished carry. At the displayed $H$ the right side is smaller than the exact unmarked gap, proving the finite comparison uniformly in the remaining intercept digits.

## The weight-two contribution in closed form

Fix positive slope $1/9$, so the inverse raw address is $9Q^{-1}(w)+k$. At width $h\ge3$ prescribe $s=1+2^{h-1}$. For the two independent copies in its inverse collision, require each low parity word and its edited partner to have weight **exactly two**. Let $C_{h}^{(2)}(k)$ be the joint probability that these mark requirements hold and the two complete raw XORs are equal. This is a specific four-corner correlation for the actual infinite section. It depends only on $k\bmod 2^h$ because the upper raw tail in each copy is Haar.

**PROVED.** For $h=3$,
$$
              C_3^{(2)}(2)-C_3^{(2)}(6)=1/24 .
$$
For all $h\ge4$,
$$
    C_h^{(2)}(2)-C_h^{(2)}(2+2^{h-1})
                       =\frac{8(h-3)}{3\,4^h}>0 .
$$
Starting at the extremal class $k\equiv2\bmod4$, at each width retain the lift of highest marked collision. The unique compatible choice is $k=2$ in $\mathbb Z_2$. Along with the two preceding small-mask conditions this characterizes $F(x)=Q((x-2)/9)$ for positive slope. This extremal criterion concerns named observables, separately from the unrestricted numerical forecast.

Indeed each admissible unordered word pair is determined by one middle bit $1\le i\le h-2$. The first word has ones at $(0,i)$ and the other at $(i,h-1)$. Write $N=2^h$. For $k=2$ their raw representatives modulo $N$ are respectively
$$
          -1-2^i,\qquad 2-3\cdot2^i-N/2.
$$
Their actual arithmetic difference is $N/2+2^{i+1}-3$. For $i\le h-3$ the first low residue is in the upper half and the second in the lower, and subtracting the canonical low residues already gives this full positive gap. Thus the upper carry is zero. Translating both residues by $N/2$ preserves the low XOR but changes the magnitude of the upper carry to one. These low XORs are distinct: they equal $N/2+1$ when $i=1$, and $N/2+2^{i+2}-3$ at $2\le i\le h-3$. At $i=h-2$ for $h\ge4$ the residues lie in the same half, so their low XOR is smaller than $N/2$ and the absolute carry is unchanged. Each unordered pair occurs with probability $2/N$ including both orientations. The change in its collision contribution is $(2/N)^2(M(0)-M(1))$ for exactly the first $h-3$ middle positions. This proves the formula without discarding any unmarked coincidence between distinct middle positions in the stated observable. At $h=3$ the one pair at $i=1$ has low residues $(5,0)$ and carry zero at $k=2$, versus $(1,4)$ and carry one at $k=6$.

## A finite transfer for the unrestricted four-corner energy

In the following display the word *section* means the high parity code after fixing the listed low raw digits. Define $H(z)=Q((z+1)/3)$, $I(z)=Q(z+1)$, $M(z)=Q(z/9)$, $T(z)=Q((z+2)/3)$ and $I_2(z)=Q(z+2)$. The two low output bits of $F$ are the low raw bits XOR 2, and its high sections at raw residues $0,1,2,3$ are $[H,I,M,H]$. The one-bit child pairs at raw residues $0,1$ for $H,M,T$ are respectively $[I,H]$, $[M,T]$, $[H,I_2]$. Their low output bits are respectively $1-e,e,e$ for raw bit $e$. Thus the transient rational states form a finite transfer with terminal native translates $I,I_2$; the latter use the ordinary input carries for addition by 1 or 2. These formulas follow by a single even or odd Terras step. In particular $F(4z)\oplus F(4z+3)=3$ for every 2-adic $z$. Globally $F$ intertwines the binary-affine involution that swaps the two low raw bits and complements both with the involution simply swapping the two low parity bits. [Single-corner stopping description](RATIONAL-SECTION.md)

For a section $U$ write $W_U(i,j)=2^{-m}\sum_z(-1)^{i\cdot z+j\cdot U_m(z)}$ at width $m$, and $E_m(U)=\sum_{i,j}W_U(i,j)^4$. Take $m=h-2$ and abbreviate $A=W_H(i,j)$, $B=W_I(i,j)$, $C=W_M(i,j)$. **PROVED.** The exact unrestricted energy is
$$
 E_h(F)=\sum_{i,j}\left[
    \tfrac12 A^4+\tfrac34 A^2(B+C)^2+
            \tfrac1{16}(B^4+6B^2C^2+C^4)\right].
$$
For fixed high masks the four low Walsh transforms are those of the vector $(A,B,C,A)$, up to the normalizing $1/4$, low character relabeling and the harmless signs from the low output translation. Each transform occurs four times across the sixteen low character pairs. Their fourth powers therefore sum to $[(2A+B+C)^4+(2A-B-C)^4+2(B-C)^4]/64$, giving the expression. Each mixed term is nonnegative in the displayed organization; for example $E_h(F)\ge E_{h-2}(H)/2+(E_{h-2}(I)+E_{h-2}(M))/16$. This calculation keeps all four corners correlated at their common stopping prefixes.

## Coarsened ternary endpoints and the actual edit kernel

**PROVED.** At width $h$ the reverse finite-edit buckets for $F$ have labels $(g,t\bmod3^{\max(g-2,0)})$, with $t$ the native canonical integer endpoint. Indeed on equal-count words $w,v$, a finite raw edit exists exactly when $9(u_w-u_v)$ is integral. From $u_w=2^h t_w/3^g-a_w$ with $a_w$ the canonical native raw residue, this is the indicated congruence. Unequal counts fail almost surely by the affine argument above. Consequently $\mathbb E_p J_h(Q)\le\mathbb E_p J_h(F)\le9\mathbb E_p J_h(Q)$ for every Bernoulli parity bias $0<p<1$; each enlarged bucket consists of at most nine native ones of equal word probability, and its pair count is the square of their summed sizes. The arithmetic numerator 2 leaves these class counts unchanged but affects the distribution among raw XOR masks.

For two equal-class words set $r_w=(9a_w+2)\bmod2^h$ and $c=(r_w+9(u_w-u_v)-r_v)/2^h$. Their complete inverse difference has low raw XOR $r_w\oplus r_v$ and high law $Z\oplus(Z+c)$. The carry ranges over a fixed finite set: $0\le u_w<2^{h-g}$ implies $|c|\le9$ for all allowable pairs. Cross collisions of the resulting finite alphabet of carries are found by the same halving recursion on the Gram matrix of their addition laws. This evaluates the complete squared norm of each column, including raw rows of arbitrarily large width, directly from the native raw sections.

**FINITE-EXACT.** With $K_F(d,s)=\Pr(F(X)\oplus F(X\oplus d)=s)$ at positive finite masks, the squared norm summed over every raw row and $0<s<2^{11}$ is $3696247/3145728=1.17500527\ldots$. At widths $2,3,4,7$ the respective values are $1/4,5/12,5/8,4141/4096$. In particular $K_F(3,3)=1/2$: the entire finite mass of this column occurs at raw difference 3. Nonnegativity gives $(K_F^n)(3,3)\ge2^{-n}$, so this contraction has spectral radius at least $1/2$. Its native counterpart is compact and has spectral radius zero. This lower bound uses resampling, with a fresh base at each step. [Native compact operator](EDIT-MASS.md) · [Exact rational carry replay](rational_carry.py)

**PROVED.** In fact $K_Fe_3=\tfrac12e_3$ since the entire positive column 3 consists of that atom. Hence $K_F^n(d,3)=2^{-n}\mathbf1_{d=3}$ for all $n\ge1$. In contrast, for Haar $X$, every positive finite $d$, and all $n\ge2$,
$$
            \Pr[F^n(X)\oplus F^n(X\oplus d)=3]=0 .
$$
A finite input edit gives a finite output edit almost surely: prior to applying $Q$ the two arithmetic inputs differ by an ordinary integer multiple of $1/9$, and the affine Haar coalescence theorem holds simultaneously for that countable family of translations. The Haar-preserving $F$ and countable intersections justify using this at every iteration, including at its observed finite intermediate mask. A raw finite pair that produces parity difference 3 must enter with raw residues $\{0,3\}\bmod4$ and leave with residues $\{1,2\}$. A second occurrence as the outgoing difference would require incoming difference 3 again, with the incompatible residues. This proves the deterministic assertion. [THM-4581(3′), affine Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

Finally, the exact energy increment for the dyadic derivative matrices is one plus the squared norm of their positive highest-conductor block. Each fixed finite entry of this block tends to $K_F(d,s)$ since its near-$s$ cylinder tends to that atom and its opposite lift has mass tending to zero. Fatou and summation thus give
$$
       \liminf_{h\to\infty}\frac{E_h(F)}h\ge 1+\|K_F\|_{\rm HS}^2
                     \ge 1+3696247/3145728=2.17500527\ldots .
$$
The argument holds in the extended reals. It gives a lower bound on the unrestricted rational-section energy from its actual finite edits. [Energy increment identity](WAVELET-LIMIT.md)
