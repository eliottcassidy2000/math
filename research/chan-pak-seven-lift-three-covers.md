# Three path-cover counts in logarithmic width, with fixed weight and Nim sum

**PROVED.** One marked tournament can set three independent residues with a number of vertices linear in the number of prescribed base-seven digits. It can do so with no neighboring ones, a prescribed central number of ones, and any prescribed Nim sum of their indices. At seven there is one exceptional direction in the Fourier calculation. Keeping it gives a five-variable quadratic with an explicit small bias.

The [original exponent lift](chan-pak-natural-count-actions.md) has one candidate $m\bmod 7^k$ for the cofactor of the upper reading at $n=4+6m$. Its largest least nonnegative representative is $7^k-1$. Changing notation for that exponent leaves the actual tournament large. Instead use the following host and retain all three of its slot counts.

## 1. Main statement

Let $w=(w_0,\ldots,w_{N-1})$ be a uniformly chosen binary word with no adjacent ones. Form $E(w)$ from an ordered chain of $N$ vertices by adding an apex beating the one sites. Write $K_s$ for the number of partitions into $s$ ordered directed paths, allowing empty slots, and
$$
 \mathbf K=(K_1,K_2,K_3),\qquad K_1=H(E(w)).
$$
These are the same digits as a Zeckendorf expansion, in position order. All path counts are ordinary integers.

There are absolute $\delta,c>0$ such that for $q\le 2^{\delta N}$ coprime to 30, every triple $b\bmod q$ satisfies
$$\Pr(\mathbf K=b\bmod q)=q^{-3}(1+O(2^{-cN})).\tag{1}$$

Now use $N=2^\ell-1$, write $\phi=(1+\sqrt5)/2$, and prescribe both
$$
 |w|=\left\lfloor N/(\phi^2+1)\right\rfloor,\qquad
 \bigoplus_{i:w_i=1}(i+1)=a,\quad 0\le a<2^\ell .
$$
The second operation is literal Nim addition. Uniformly in $a,b$, the conditional probability in (1), multiplied by $q^3$, is within
$$
 6\cdot7^{-5/2}[7\mid q]+O(2^{-cN})
 \tag{2}
$$
of one, after shrinking constants. In particular **all triples occur**. At any sufficiently large such width there are $\gg\phi^N/(N^{3/2}q^3)$ realizations per triple and Nim sum. One may drop the Nim sum and use every sufficiently large $N$ with the same central weight and a lower bound $\gg\phi^N/(\sqrt N q^3)$.

The price for $q=7^k$ is $O(k)$ vertices, optimal in order for this word family by counting addresses. This is a width and existence result. It does not bound the running time of finding a suitable word by exhaustive search. The [applications to paired shells](chan-pak-seven-lift-shells.md) explain what this buys toward exact hits and what it leaves open.

## 2. A kernel with six geometric progressions

The [binary inversion cost](chan-pak-carry-sieve.md) counts extra paths with a single apex on an ordered list. Choose the apex slot in $s$ ways and assign each chain vertex independently to one slot. A pair $i<j$ with $w_i=1,w_j=0$ affects the apex slot if both lie there. If there are $u$ intervening sites there, its contribution is $2^u+[u=0]$. Sum over the intervening assignments. With $d=j-i$ one obtains
$$
 K_s=s^{N+1}+\sum_{i<j} w_i(1-w_j)s^{N-d}
       \big((s+1)^{d-1}+(s-1)^{d-1}\big),\quad 0^0=1. \tag{3}
$$

Take a nonzero Fourier character of $\mathbf K$, in reduced form $e((b_1K_1+b_2K_2+b_3K_3)/m)$ with $e(t)=\exp(2\pi i t)$, $m\mid q$, $m>1$, $\gcd(b_1,b_2,b_3,m)=1$. Set $A=b_1,B=2^Nb_2,C=3^Nb_3$ modulo $m$. Fractions with denominators dividing powers of six are read modulo $m$. The coefficient of $w_i(1-w_j)$ in the numerator is
$$
 \kappa(d)=\sum_{z\in\mathcal Z} a_z z^d + A[d=1],
\quad
 \begin{array}{c|rrrrrr}
 z&2&1/2&3/2&2/3&4/3&3/4\\ \hline
 a_z&A/2&B&B/3&C/2&C/4&0 .
 \end{array}\tag{4}
$$
On legal words the last adjacency correction is linear. The three reciprocal differences $a_z-a_{1/z}$, for $z=2,3/2,4/3$, are a triangular invertible transform of $A,B,C$. In particular their reduced denominators after division by $m$ have least common multiple $m$.

We prove exponential decay even after multiplying by **any** linear phase in the bits, apart from the six characters in section 5. The proof extends the [two-direction digit estimate](chan-pak-carry-sieve.md). It uses a comparison across a free block to keep the terms at reciprocal ratios apart.

## 3. Large conductors. Compare both sides of a block

Choose $z=2,3/2$ or $4/3$ for which $(a_z-a_{1/z})/m$ has denominator at least $m^{1/3}$. Define the integer polynomial
$$
 P_z(X)=\prod_{u\in\mathcal Z,\ u\ne z}(\operatorname{den}(u)X-\operatorname{num}(u)).
$$
Then $P_z(z)(a_z-a_{1/z})/m$ has reduced denominator $Q\gg m^{1/3}$, since the multiplier is a fixed nonzero rational. All denominators here are understood after replacing the small rational units by modular inverses.

Use disjoint packets $Y^-,X,Y^+$ of contiguous sites with single separator bits between blocks and packets. Use $r=\lfloor\log_4 Q\rfloor-2$ sites for $X$, and $L+7$ sites for either $Y$, with $L=\lceil\log_2 m\rceil+2$. Condition on the separators and leftover bits. All free blocks are then independent uniform legal words subject to their two boundary conditions. We use $\gg N/\log m$ packets, taking $\delta$ sufficiently small.

Cauchy–Schwarz on the $Y$ variables bounds the squared absolute mean by the average over independent $X,X'$ of the absolute mean of a linear phase in $Y$. Here $X,X'$ stand for **all** central blocks, and $\Delta_j=X_j-X'_j$. Up to a common sign the coefficient at a $Y$ site $i$ is
$$
 c_i=m^{-1}\sum_{j\in X}\Delta_j\kappa(|i-j|)\pmod 1.
$$
All linear twists have disappeared. On each $Y$ block the absolute mean is at most
$$
 \exp\left(-c_0\sum_{i\ {\rm interior}}\|c_i\|^2\right),\tag{5}
$$
where $\|t\|$ denotes distance to the nearest integer. To see this, group the interior centers by index modulo four. Keep disjoint triples around one class, conditioning on all remaining bits. Every triple admits 000 and 010 with probabilities at least $1/5$ each. The squared modulus identity for convex averages bounds each factor by $\exp(-c_1\|c_i\|^2)$. Use the strongest of the four estimates.

Apply $P_z$ in the forward shift to the interior coefficients. The sum of squared distances of the filtered sequence is bounded by a fixed multiple of the unfiltered one by the triangle and Cauchy inequalities. On either side this leaves $L$ successive values of the form $z^i u_\pm/m$ modulo one. Equivalently take the amplitudes $u_\pm$ modulo $m$. For the two blocks surrounding one $X$,
$$
 (u_+-u_-)/m
 =\frac{P_z(z)(a_z-a_{1/z})}{m}\sum_{j\text{ in this }X}\Delta_j z^{-j}
 \pmod1 . \tag{6}
$$
Indeed every more distant input lies on the same side of both test blocks. Its contribution cancels. This difference depends only on the local pair $X,X'$.

**Counting small phases.** Write $z=a/b>1$ in lowest terms. For either $Y$ take the centered integer representatives $y_i$ of $z^iu_\pm\bmod m$ for those $L$ sites. Their carries satisfy $b y_{i+1}-a y_i=t_i m$ with $|t_i|\le4$. If both neighboring distances are less than $1/8$, the carry is zero since $a+b\le7$. When $\sum_i\|y_i/m\|^2\le\eta L$, at most $128\eta L$ carries can be nonzero. A given carry pattern restricts the first integer to a progression modulo $b^{L-1}$ and an interval of length at most $m(b/a)^{L-1}$. In fact any two choices differ by a multiple of $b^{L-1}$ whose last difference is scaled by $(a/b)^{L-1}$.

Thus there are at most $1+m/a^{L-1}\le2$ choices per pattern. Hence the number of possible small-energy amplitudes is at most $\exp(o_{\eta\to0}(1)L)$ up to a constant, by summing $\binom{L-1}{j}8^j$ over the indicated carry counts.

For fixed $X'$ the right side of (6) is injective in the local $X$. After removing an invertible common factor this is the distinctness of length-$r$ binary polynomials at $b/a$ modulo $Q$. Clear $a^{r-1}$. A nonzero difference has magnitude below $4^r<Q$ since $\sum_{i=0}^{r-1}a^{r-1-i}b^i=(a^r-b^r)/(a-b)$. It cannot vanish over the integers by the rational root theorem. Each local word has probability $O(\phi^{-r})$ even with prescribed boundaries. Thus the event that **both** amplitudes have small energy is contained in a local event on $X,X'$ of probability $\exp(-\Omega(L))$ for sufficiently small fixed $\eta$, since $r\gg L$ for large $m$. Outside the local event (5) costs $\exp(-\Omega(L))$ in this packet. The local events are independent. Multiplication proves exponential decay in $N$.

## 4. Small conductors. Exactly one exceptional line at seven

At bounded $m$ the same filter and (6) work whenever one of the three filtered differences is nonzero modulo $m$. Use a central triple with choices 000 and 010 and test blocks of length eight. The local pair 010 versus 000 has probability at least $1/25$. Then the two filtered amplitudes differ, so at least one filtered value has distance at least $1/m$ from zero. This costs a fixed factor per packet after averaging.

In the three products $P_z(z)$ the only nonunit factor at primes above five is a single 7 at $z=4/3$ from the difference with $3/4$. This follows by the six fractions in (4). Hence all three filters fail exactly when
$$ A/2=B,\qquad B/3=C/2,\qquad 7C=0\pmod m.$$
Primitivity forces $m=7$ and $(A,B,C)$ to be a nonzero multiple of $(2,1,3)$. There are six such characters, regardless of the width.

## 5. The five-dimensional quadratic left by six residue classes

Work first with $(A,B,C)=(2,1,3)$ in $\mathbb F_7$. Let $k(d)$ be the geometric part of (4) extended to all integer $d$. It is even and periodic of period six. Its frequencies are precisely the five nonidentity sixth roots in $\mathbb F_7^\times$, all with nonzero coefficient. In particular $k(0)=4$. Put $D_r=\sum_{i\equiv r\bmod6}w_i\bmod7$ for $r=0,\ldots,5$ and $W=\sum_r D_r$.

Apart from a constant and a term depending only on the last bit, the exceptional numerator equals
$$
 \ell(D)+2W-\tfrac12\sum_{r,s}k(r-s)D_rD_s . \tag{7}
$$
Here $\ell$ is linear and vanishes on the constant vector. Indeed the coefficient of a left one before subtracting the pair interactions is a sum of geometric prefixes. With $t=N-1-i$ the number of subsequent sites, these give
$$
 A(2^t-1+[t>0])+B((3/2)^t-(1/2)^t)+C((4/3)^t-(2/3)^t).
$$
The first part is $A2^t$ except at the last bit. The adjacency product is zero by legality. Completing the symmetric quadratic adds $k(0)W/2=2W$. Its matrix has kernel precisely the constant line by the five frequencies. It is nondegenerate on the complementary space $\sum D_r=0$ since $6\ne0$ in the field.

For a uniform legal word, even conditional on a fixed last bit, $D$ is exponentially close to uniform on $\mathbb F_7^6$. For any nontrivial character choose linearly many separated triples with centers in a residue class with nonzero coefficient. Condition outside and compare 000 with 010 as in (5). Therefore (7) has exponentially small nonconstant Fourier means, by averaging along the constant line where the term $2W$ varies. This completes the exceptional case of (1).

### Keeping weight and Nim sum

For a fixed last bit the probability of the central weight in section 1 is $\asymp N^{-1/2}$ by the legal-word count $\binom{N-w+1}{w}$ at weight $w$ and Stirling's formula. Fixing the last bit 0 leaves length $N-1$, and fixing it 1 forces a penultimate zero and leaves length $N-2$ at weight $w-1$.

Conditional on that weight, the last bit and a requested Nim sum, $D$ is exponentially close to uniform on the affine hyperplane $\sum D_r=w\bmod7$. The Nim sum itself has probabilities $(1+O(2^{-cN}))/2^\ell$ given the weight and last bit. To see both statements, use Fourier inversion of the exact weight and the Nim sum. The site phases have the form
$$
 \theta+\lambda_{i\bmod6}/7+\chi(i+1)/2 ,
$$
where $\chi$ is a binary linear functional on the $\ell$-bit labels, interpreted as 0 or 1. For nonconstant $\lambda$ take two residue classes with different coefficients. Their possible phases are separated across classes by at least $1/14$, regardless of the Walsh signs. Thus a positive fraction of the positions stay a fixed distance from integers for any weight frequency $\theta$. For constant $\lambda$ and nonzero $\chi$ the same follows from balance of $\chi$ on the nonzero labels. Use (5) or its separated-triple proof. The polynomial cost of conditioning and summing the Walsh characters is absorbed by exponential decay. With no Nim constraint the argument applies to every length.

On each such hyperplane the complete normalized quadratic sum of (7), or of any nonzero scalar multiple, has absolute value $7^{-5/2}$. Square its modulus and difference in the five-dimensional translation space. Nondegeneracy kills every nonzero translation by character orthogonality. Mixing the two possible last bits can only reduce the bound up to exponentially small errors. All other characters from sections 3–4 still decay exponentially under these constraints since the estimates allow arbitrary linear twists. When the last bit is pinned, it may simply be left outside the packets.

Fourier inversion on the three counts proves (1) and (2), taking $\delta$ small enough to absorb $q^3$ exponential errors. The main term in (2) stays positive even after all six exceptional contributions. Finally the central-weight word count is $\asymp\phi^N/\sqrt N$. This proves the stated multiplicities.

**Reproduction.** The [checker](../04-computation/experiments/chan_pak_seven_lift.py) tests (3) on all binary words through length eight, computes the exact filter constants, verifies (7) and its rank, and tests the two marked residues on finite legal words. Run `python3 -B 04-computation/experiments/chan_pak_seven_lift.py`. The estimates above hold for unbounded widths and do not rely on extrapolation.

## 6. Prime-friendly restrictions at three and five

For $N=2^\ell-1\ge3$ impose the final bit zero. Put $w_*=|w|$ at the same central weight and prescribe the alternating sum $u=\sum_i(-1)^i w_i\bmod3$. The bounds of section 1 remain true for these conditional distributions. Indeed the extra weight phase in the separated-triple argument has values $\pm j/3$. A nonconstant $\lambda$ still forces separation by at least $1/42$ across two residue classes. For constant $\lambda$ and $j\ne0$ the two parities are separated even allowing Walsh signs. Thus the alternating sum is uniform up to exponential error. The quadratic bias at seven depends on the weight, fixed last bit and target modulo seven only.

Equation (3) gives, modulo three,
$$
 H=1+u+(u^2-w_*)/2,\qquad K_2=H,\qquad K_3=0.
$$
For the first identity sum the geometric prefixes, using the final zero, and complete the square as in (7). The second follows by substituting $s=-1$ in (3) at odd $N$. Some $u$ always gives $H\ne0$ because a nonzero quadratic cannot vanish everywhere on the field.

Use the following four readings of this same host,
$$
 R=4K_3+10K_2-3H,\quad S=15K_2-7H,\quad M_\pm=4K_3+9K_2\pm H .
$$
One can add to the joint law of $\mathbf K\bmod q$ the residue of **any one** of $R,S,M_-,M_+$ modulo five. Its distribution is uniform and independent up to exponentially small absolute error per joint residue, even after all the restrictions above. We make no assertion of joint independence of all four modulo five.

For a character with a nontrivial fifth part, the large-conductor argument is unchanged. At bounded conductors the three filter constants are $120,-15/4,140/81$. If all projected differences vanish then $m\mid35$ by the triangular system, as each constant times its corresponding difference vanishes. Thus $m=5$ or 35. At five the only geometric frequencies are $2,3=2^{-1},-1$. The first two coefficients are $A/2$ and $B+C/4$ with the width normalization of (4). At $N\equiv3\bmod4$ these coefficients are respectively $(1,2),(4,0),(2,4),(3,4)$ for $R,S,M_-,M_+$, reduced modulo five. In every case they differ.

To see a uniform contraction, use separated central triples as in section 4. For center $j$ supply test triples centered at $j-7,j+5$ and leave enough separation that no other input triple lies between them or touches those tests. All outside contributions to the two center coefficients agree because 12 is a common period of the geometric terms modulo 5 and 7. The central difference 010 versus 000 gives $\kappa(5)-\kappa(7)$ up to sign, nonzero modulo five because the two reciprocal coefficients differ. Thus at least one center pays a fixed loss. Independent repetitions complete the proof.

**FINITE-EXACT at 31.** Across all $\binom{24}{8}=735471$ legal length-31 words of weight eight (here the last bit is free), all $32\cdot343=10976$ pairs of Nim sum and triple modulo seven occur. Class sizes range from 8 to 293. With Nim sum 23 there are exactly nine words giving $R\equiv23\bmod49$, $S\equiv23\bmod7$ and $M_-\equiv0\bmod7$. These finite counts illustrate the constraints simultaneously. They do not set a cutoff for the asymptotic theorem.
