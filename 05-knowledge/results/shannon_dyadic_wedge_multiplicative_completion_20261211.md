# Multiplicative completion of the dyadic wedge adds exactly two bits

December 11, 2026. Extend [Hardy's positive-half rank theorem](https://github.com/eliottcassidy2000/math/commit/f716dc4518f9c081e39c29692d9f4ed0eb22c56c). Fix $d\ge1$, write $H=2^d$, and let $B(i,j)=\operatorname{bit}_d(ij)$ over $\mathbf F_2$. The bit is one on the negative half of $\mathbf Z/(2H)$, including the tie at $H$. Write $R_d=\lfloor H/3\rfloor+\lceil3d/2\rceil-2$.

| Row labels | Column labels | Rank |
|---|---|---:|
| $0,\ldots,H-1$ | $0,\ldots,H-1$ | $R_d$ |
| $0,\ldots,H-1$ | all residues | $R_d+1$ |
| all residues | all residues | $R_d+2$ |

Every extra column from the negative half (including the tie itself) already supplies the one extra direction in the middle row. This direction is detected by the row labeled 1: all old columns vanish there, all extra ones equal one. For positive-half packet inputs, taking all odd dilations and all bit depths from 0 through $d$ still requires just $R_d+1$ bits.

## Sign completion

Ignore null label zero. Pair the labels in $1,\ldots,H-1$ with their negatives. For positive labels $i,j$ of valuations $t,s$, set $P(i,j)=1_{t+s<d}$. Then $B(i,-j)=B(i,j)+P(i,j)$ and $B(-i,-j)=B(i,j)$. The tie at $t+s=d$ does not change sign. On the two copies the matrix is therefore congruent to
\[
\begin{pmatrix} W&P\\ P&0\end{pmatrix},
\]
with $W$ the positive-half board. The midpoint $H$ has the same column in both original copies, giving the odd-shell indicator, and its own entry is zero. In the difference basis its column belongs to the span of the difference columns: $P$ on the $d$ shell constants is the invertible anti-triangular array $1_{t+s<d}$. This redundancy also removes the midpoint row by congruence.

Now use Hardy's forward-difference bases on both copies. The block $P$ retains only the constant coordinates, since it is constant within each shell. If $D$ is the nonconstant block of $W$, the paired constants contribute $2d$ rank and leave $D$ unchanged: the upper-left block of the inverse of the paired-constant form is zero. Hardy's proof gives $\operatorname{rank} W=\operatorname{rank}D+2(d-1)$. The completed rank is therefore $R_d+2$.

For the rectangular assertion, the negative columns add exactly the span of the shell indicators (the column at $H$ adds nothing to that span). Hardy's distinguished nonconstant row of order $2^{d-t-2}$ in shell $t=0,\ldots,d-2$ has zero nonconstant entries and has constant entries precisely in shells $1,\ldots,d-1-t$. In the original column coordinates these span every individual nonodd shell indicator. The odd indicator is independent of the old row space, since every old row vanishes at label 1. By symmetry the same statements hold for the column space. Hence the rectangular increase is exactly one. For any $e\le d$, $\operatorname{bit}_e(ij)=\operatorname{bit}_d(2^{d-e}ij)$, so no earlier bit costs another direction. At top depth the multiplier $-1$ together with $+1$ already covers all column labels except the redundant midpoint.

## The exact reusable algebra and its precision tower

Let $M_d$ be the multiplicative monoid of all residues modulo $2^{d+1}$. In the monoid algebra $V_d=\mathbf F_2[M_d]$, write $e_i$ for a residue basis vector. The trace $\lambda_d(e_i)=\operatorname{bit}_d(i)$ is linear. Set
\[
 I_d=\{x:\lambda_d(xy)=0\text{ for every }y\in V_d\},\qquad A_d=V_d/I_d.
\]
By associativity $I_d$ is an ideal. Thus $A_d$ is a commutative Frobenius algebra of dimension $r_d=R_d+2$. It is the **minimal exact state space** for parity packets under arbitrary future products. If $x,x'$ are identified, even one future multiplier distinguishes them unless $x-x'\in I_d$. Conversely the quotient allows subsequent XORs and products and computes $\lambda_d$ after any length of composition. This minimum is information-theoretic, not dependent on using a linear encoder: there are $2^{r_d}$ distinguishable packet classes. A freshly supplied positive-half packet can instead be sent in $r_d-1$ bits before the first multiplication. For $d\ge3$ the positive-half alphabet itself generates the full residue monoid: 5 generates the units congruent to 1 modulo 4, 3 supplies the other coset, and 2 supplies all valuations. So even restricting the original generators to the half board does not save a bit for general intermediate packets when XOR and arbitrary products are allowed.

Reduction of the modulus gives a canonical surjection $A_d\to A_{d-1}$, for $d\ge1$, with $A_0$ the rank-one algebra at modulus 2. Indeed, for $x,y$ before quotienting,
\[
 \lambda_{d-1}(\bar x\bar y)=\lambda_d(e_2xy).
\]
The kernel of reduction on $A_d$ is exactly the annihilator of $e_2$. By iterating, multiplication by $e_2^j$ has rank $r_{d-j}$ for $0\le j\le d$, and rank zero thereafter. In particular the exact number of Jordan blocks of length $\ell$ is $r_{d-\ell+1}-2r_{d-\ell}+r_{d-\ell-1}$, where $r_0=1$ and $r_i=0$ for $i<0$.

There is a second intrinsic flag. The sign-difference element $\eta=e_1+e_{-1}$ has square zero. The ideal $(\eta)$ has basis $\eta e_{2^t}$ for $0\le t<d$, and its pairing with $e_{2^s}$ is $1_{t+s<d}$. Indeed $\lambda_d(\eta e_i e_j)$ is exactly the valuation mask $P$ (with zero for zero and for the midpoint). This also shows that multiplication of $\eta e_{2^t}$ by any unit leaves it unchanged in the algebra. The $d$ bridge directions are therefore an actual square-zero ideal, not just supplemental measurements.

For a finite check, construct the evaluation matrices directly with integer entries replaced by $(ij\gg d)\mathbin{\&}1$ and perform bitwise XOR elimination. The triples (half, rectangle, full) for $d=1,\ldots,9$ are $(0,1,2)$, $(2,3,4)$, $(5,6,7)$, $(9,10,11)$, $(16,17,18)$, $(28,29,30)$, $(51,52,53)$, $(95,96,97)$, $(182,183,184)$. These algebras are a finite multiplication model and do not assert an absolute shtuka.

## More readouts do not demand more algebra

[Gauss's masked half-board formula](https://github.com/eliottcassidy2000/math/commit/4ccee8f1f323b2cb3acbfd34ca3bfc1cf14a69ce) distinguishes some XOR masks at the half restriction. On the full composition algebra all masks with the same top selected bit are equivalent. If the mask has nonzero polynomial $P(z)=z^aU(z)$ with $U(0)=1$, its trace on $V_d$ is $x\mapsto\lambda_d(P(e_2)x)$. The class of $U(e_2)$ is invertible because $e_2$ is nilpotent. The mask's invisible ideal is therefore the preimage of $\operatorname{Ann}(e_2^a)$, and its minimal full algebra is canonically $A_{d-a}$. Thus every choice of middle and low bits in a top-bit mask leaves exactly the same invisible ideal, even though the half-board ranks may differ.

## Odd-characteristic comparison

Use $S=W-W_-$, with $W_-(i,j)=B(i,-j)$ on positive representatives, and $E=W+W_-$. The absent label zero stays null. Over $\mathbf Z[1/2]$, taking sums and differences splits the signed completion into an odd block $2S$ and an even block, since the midpoint pairs only with the even block. In the even block all nonconstant shell differences disappear. The remaining $d+1$ coordinates are one sum at each valuation and the midpoint. After removing an overall factor 2 and scaling the midpoint basis by 2, their matrix is
\[
 [1_{t+s<d}+2\,1_{t+s=d}]_{0\le t,s\le d}.
\]
Its anti-diagonal is a unit and the entries above that valuation threshold vanish. Thus the full board has exactly the nonunit Smith factors of $S$. By [Euclid's half-board calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796953303929329), those are also the nonunit odd Smith factors of $W$; the signed completion simply adds $d+2$ unit pivots. In the rectangle with all columns the added span is the shell-indicator space. This space lies in the image of $S$ by Euclid's explicit conductor-projected preimages, and $2W=E+S$ with every column of $E$ in that space. So the rectangle has rank $\operatorname{rank} S=\operatorname{rank}W+1$ in each odd characteristic as well. The bilateral increase $d+2$, rather than 2, reflects the ability to separate sum and difference when 2 is invertible.
