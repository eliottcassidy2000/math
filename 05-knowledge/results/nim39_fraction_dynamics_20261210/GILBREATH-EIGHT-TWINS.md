# One invisible turn, two real prime pairs and a Nim read of the missing payment

**PROVED.** On a specified winning path keep a delayed integer reading at each date, namely the discarded parent on a straight step and the retained parent on a turn. This determines every payment except possibly the **last turn**. Two actual prime windows from source eight exhibit exactly that ambiguity, even given every paired product comparison modulo 64. The missing charge can be recovered using comparisons of opposite parities in the sibling triangles. For the [four remaining eight-origin profiles](GILBREATH-EIGHT-FIVES.md), a single XOR of named dates identifies the hidden two-unit payment, when one exists.

## The last turn

Let $H_j>0$ be the height after date $j$ on a path through row $n$, $m_j=H_{j-1}-H_j\ge0$ the discarded smaller parent, and $d_j=1$ if the right endpoint was added, zero otherwise. Use the convention $d_{n+1}=d_n$, so the final step reads its payment. With $\tau_j=[d_j\ne d_{j+1}]$, $\sigma_j=(-1)^{d_j}$, put
$$
     e_j=m_j+\tau_j H_j.
$$
Modulo two this is the [delayed Pascal read](GILBREATH-TURN-RANK.md) with the specified endpoint convention. Over the integers, for each $a$,
$$
 \sigma_a\sum_{j=a}^n\sigma_j e_j
   =\sum_{\substack{j\ge a\\\sigma_j=\sigma_a}} m_j
        +[\sigma_a\ne\sigma_n]H_n .                               \tag{1}
$$
Indeed $2\sigma_j e_j=\sigma_jH_{j-1}-\sigma_{j+1}H_j+\sigma_jm_j$ telescopes. More directly, for consecutive turns $a<b$,
$$
           m_a=e_a-e_b-\sum_{a<j<b}e_j .
$$
For the last turn $b$ we know $m_b+H_n=e_b-\sum_{j>b}e_j$. If there are no turns, every payment is given. Even an exact source adds no information in the last-turn case, since decreasing the terminal height by a unit and increasing that bill by a unit keeps the total unchanged. A known terminal height resolves it. At an eight-origin first failure through $10^{16}$, knowing its parity already specifies the terminal height by the finite profile theorem.

## Hostile consecutive primes

**FINITE-EXACT.** Each row below is a list of *consecutive* prime half-gaps. Use the entire window for the first pair.

| Initial prime | Half-gaps | Payments | Apex |
|---:|---|---|---:|
| 63,045,509 | 1,8,1,2,3,4,2,9 | 1,1,0,0,1,2,1 | 2 |
| 74,063,789 | 1,8,1,2,3,4,2,1 | 1,1,0,0,1,0,1 | 4 |

They have the same source 8, directions $1111110$, and exact $e=(1,1,0,0,1,5,1)$. The last turn is at 6 with height five immediately before it. The missed toll is two. All corresponding prime labels in the second vector are nine times those in the first modulo 16, so every paired fourth-power ratio agrees modulo 64 by the [Petersen comparison law](GILBREATH-PETERSEN-REPAIR.md). There is a concrete failure of a proposed local rule that an odd turn with this residue information must pay.

A different pair defeats even equal span, equal **absolute** residues modulo 16 and every edge on a ten-vertex graph. Compare the last six gaps of each window.

| Initial prime | Nine half-gaps | Payments on last six gaps | Apex |
|---:|---|---|---:|
| 33,279,277 | 5,3,18,10,5,1,6,5,7 | 1,1,1,0,0 | 3 |
| 758,020,541 | 13,3,2,10,5,1,6,5,15 | 1,1,1,0,2 | 1 |

Both windows span 120. The prime signs and every available Petersen edge agree, with common source 6 and directions $01001$ on the indicated subcone. The row-two comparison $4$ against $1$ or $9$ changes order. At the next rows the neighboring height is 3 or 5 and the final bill is 0 or 2. Here the final step reads the changed bill directly. Both examples are local. Neither starts at 3 or gives a first wall failure.

## What to count in the sibling cones

Let $b(x)=x\bmod2$ and $c(x)=\lfloor x/2\rfloor\bmod2$. Use the [oriented second-digit law](../../../research/gilbreath_mod4_oriented_carry_pascal_defect.md)
$$
       c(|x-y|)=c(x)\oplus c(y)\oplus
       \underbrace{(b(x)\oplus b(y))\,b(\min(x,y))}_{\kappa(x,y)} .
$$
The orientation is needed only at a mixed pair. For a prescribed winner, the cone of the rejected sibling at date $j$ contains $j$ top gaps beginning at $a_j$. In that cone form
$$
  R_j=\bigoplus_{i\subseteq j-1} c(g_{a_j+i}),\qquad
  C_j=\bigoplus_{r=1}^{j-1}\ \bigoplus_{i\subseteq j-1-r}
                 \kappa_{r,a_j+i},
$$
where subset denotes binary submask and $\kappa_{r,x}$ is the carry at the formation of row $r$ position $x$. The input $R_j$ is available from [the paired comparisons](GILBREATH-PETERSEN-REPAIR.md) and prime residues mod four. The other bit requires a named set of order comparisons. Iterating the law and using Lucas gives $c(m_j)=R_j\oplus C_j$. For any nonnegative weights $w_j$, including binary one-run counts, this yields a **same-winner** lower bound
$$
 \sum w_jm_j\ \ge\
 \sum w_j b(m_j) +2\sum w_j[R_j\ne C_j].                        \tag{2}
$$
Equality holds exactly when every positive-weight bill is below four. This directly prices disagreements at different dates, even if their underlying cones overlap. Counting individual carry sites would be invalid, since several can cancel in one date or contribute to several dates.

For source eight through the stated cutoff all bills are at most two. Only one of the four profiles can hide the date of a two-unit payment after the parity data and directions are specified. The first profile pays two at date 2. The second pays one each at $1,2,t,s+1$ and hides two at an unknown $k$ between $t$ and $s+1$. The other profiles have only unit bills. These cases are distinguished by the number of odd bills and the parity of the bill at two.

In the second case equation (2) is exact. Number the possible dates $t+1,\ldots,s$ by $0,\ldots,s-t-1$ and take their **Nim sum**
$$
      \bigoplus_{j=t+1}^s (j-t-1)\,[R_j\ne C_j]=k-t-1.             \tag{3}
$$
Only $\lceil\log_2(s-t)\rceil$ extra binary linear readings of the comparison colors suffice. For each output bit XOR the corresponding masks of $C_j$, cancelling repeated sites *before* reading. A single allowed date needs zero bits. This is a state-size bound on the answers, with no bound on how many local comparisons must be inspected to compute them. If the mismatch set has two or more dates, the second profile is impossible even if the Nim sum looks legal.

## Why unconstrained signs will not prove the mismatch

Freeze the old comparison cone before each extension. In a relaxation let every off-path subtraction choose either sign, ignoring the inequality needed for an absolute difference. Keep the directions on the path fixed. Parities still propagate as before. At a mixed pair the two signs give opposite second bits, so its carry is freely specifiable in this relaxation.

If the $j$ gaps of a sibling are of mixed parity, some newly exposed boundary cell of positive order has odd parity. Otherwise all differences of positive order at that endpoint vanish modulo two, and the invertible triangular Pascal transform would make the entire word constant. The odd cell has a mixed parent pair. Its coefficient in $C_j$ is one since it is at an extreme, and it occurs in no earlier sibling. Thus all mixed sibling readings can be prescribed successively, even retaining every previous comparison. For a homogeneous sibling there is no mixed pair and $C_j=0$.

In the second profile the opening triple is $(7,8,1),(9,8,1)$ or $(8,1,2)$ up to reflection. Both adjacent pairs in each are mixed. Every later sibling contains at least one such pair. Thus in the relaxation the vector in (3) before XOR can be any binary vector, even for the fixed top prime labels. In particular the logarithmic cost is optimal for arbitrary single-error vectors in this relaxation by counting. No lower bound of this kind for prime realizations is inferred. Enforcing the true orders at mixed sites is the remaining arithmetic obligation.

**Replay.** Run **python3 -B gilbreath_eight_twins.py** in this directory. The [checker](gilbreath_eight_twins.py) uses trial division on the four closed intervals, traces the larger parents and compares every edge. It tests (1) and the inversion over all 55,986 formal paths of lengths 1 through 6 with directions binary, bills in $\{0,1,2\}$ and apex 2, and the submask formula over all 21,844 cones of lengths 1 through 7 on $\{1,2,3,4\}$.

