# A pair of gains forces the six-neighbor exchange

**PROVED for fixed reference rows and incidence.** Each exterior site has at most **1,768** candidate six-neighbor exchanges, down from the earlier [2,492,880](../cassidy_near_zero_20261229/colors.out). For a random placement of the ball, the sum of the individual collision probabilities over all rows and all exchanges of sizes five through eight is below $0.92$ in a fixed chart. This is a one-row test, independent of the second identity in [the reconstruction proof](READINGS.md).

## The common part of two exchanges

Write $A$ for the losses and $F$ for the gains at one fixed row. The five coordinates of a site are its branch and its four erased labels. Each gain $z$ meets five prescribed distinct old neighbors in their coordinates. Denote this five-set by $D_z$. All five must be lost. In the other direction each loss is met by precisely five gains. These statements use [coordinate uniqueness](../cassidy_near_zero_20261229/LATIN.md#a-latin-square-forces-a-defect-at-the-other-end).

If two exchanges of size $d$ share $d-4$ gains, they are identical. Indeed every loss is met by at least one shared gain since only four gains are left out. The union of the five-sets of the shared gains therefore gives both lost lists. A gain outside the first list in the second exchange would need to meet the first list in all five coordinates. The shared gains meet none of those labels in the same position, since they are in the second list too. Only four other gains remain and each can agree in at most one coordinate. This is impossible.

For $d=6$ the coordinate-free cross pairs give the exceptional perfect matching of [the repair theorem](SIX.md). Each gain misses one loss and these missing losses are distinct, so two gains determine all six losses immediately. The argument above recovers the rest of the gains as well.

## Counting companions of $z$

Fix one gained $z$. For any possible companion $w$ in the gained list put $r_w=|D_w\cap D_z|$. When $5\le d\le8$,
$$
                   10-d\le r_w\le5,\qquad
            \sum_{w\in F\setminus\{z\}}r_w=20 .
$$
Indeed each of the five losses met by $z$ needs four other gains.

Let $n_r$ count all distinct possible companions with overlap $r$, taking the union across these four sizes. Then
$$
                   n_2+3n_3+6n_4+10n_5\le130.                     \tag{1}
$$
For each of the ten pairs of losses met by $z$, prescribe the two coordinates in which $w$ meets them. They must be different. For each loss its $z$-coordinate is forbidden, since $w$ and $z$ cannot agree there. Of $4\cdot4$ assignments, three use the same coordinate, leaving 13. Each assignment determines at most one site by coordinate uniqueness. This counts a companion of overlap $r$ exactly $\binom r2$ times if only realized assignments are counted.

Let $c_d$ be the number of exchanges of size $d$ containing this $z$. The first section means that **any $d-5$ companions of $z$ belong to at most one of them** at the given size. In particular $c_5\le [n_5\ge4]$ and $c_6\le\lfloor n_4/5\rfloor\le4$. There are at most [2,652 possible gains](../cassidy_near_zero_20261229/COLORS.md#why-one-placement-can-detect-every-five-by-five-square) per row. Divide by the number of ways of choosing $z$ in an exchange. This gives $\lfloor2652/5\rfloor=530$ and $2652\cdot4/6=1768$ respectively.

## The two larger sizes

Write $(a,b,c,d')=(n_2,n_3,n_4,n_5)$. At size seven the six overlaps are either $(3,3,3,3,3,5)$ or $(3,3,3,3,4,4)$. Pack pairs of companions by their two overlaps. Both types use at least six pairs of threes. The first uses ten pairs of threes and five mixed $(3,5)$ pairs. The second uses six pairs of threes, eight mixed $(3,4)$ pairs and one pair of fours. Thus $c_7$ is at most the smaller of
$$
 \left\lfloor\binom b2/6\right\rfloor,\qquad
 \left\lfloor\min(bd'/5,\binom b2/10)\right\rfloor+
 \left\lfloor\min(\binom c2,bc/8,\binom b2/6)\right\rfloor .
$$

At size eight pack triples. Give the triples these nonnegative integer weights according to their sorted overlaps, and zero otherwise.

| Triple | 224 | 225 | 234 | 235 | 244 | 245 | 255 | 333 | 334 | 335 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weight | 7 | 20 | 51 | 84 | 74 | 77 | 124 | 50 | 65 | 48 |

These are a finite linear programming certificate. Each of the seven nondecreasing lists of seven overlaps in $[2,5]$ summing to 20 receives weight at least 1,000 from its 35 triples. Hence $c_8$ is bounded by the total triple weight of the pool divided by 1,000, rounded down. For example the available weight from type 224 is $7\binom a2 c$. No optimality of the weights is required.

## Finite universe

By monotonicity one can pad (1) to equality with extra overlap-two companions. There are 2,539 nonnegative integer profiles at equality. Use the above bounds in
$$
                 n\cdot2652\sum_{j=5}^8 c_j P_j/j
$$
with $n=2968$ and [the exact shell probabilities](READINGS.md#exposing-the-first-test). This is a union bound after maximizing the entire expression per fixed $z$, since each exchange of size $j$ has $j$ choices of marked gain. The maximum over the relaxed profiles is below $0.919819$, attained in this calculation at $(30,20,0,4)$. No such incidence profile is asserted to exist. The [checker](marks.py) verifies the seven weights and the profile maximum with exact integers and rational probabilities. Run `python3 -B marks.py | diff -u marks.out -` to reproduce [the result](marks.out).
