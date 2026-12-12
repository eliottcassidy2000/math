# An actual doubly interlaced count on which denominator nine wins at every width

Let $F_2=Q((x-2)/9)$, $F_3=Q((x-14)/27)$ and $U(x)=Q(x+1)$. Write $E_h$ for the successful ordered triple count divided by $4^h$, $A_h(V)=E_h(V)-(3-2^{1-h})$ for its nondegenerate part, and $L_h(V)=2^h\Pr[\operatorname{wt}(\bigoplus_i V(X_i))=1]$ on a uniform raw XOR-zero quartet. Both $A_h$ and $L_h$ start at zero. The following test is applied to the **same output quartet** under both inverse decodings. Every selected success has its ordinary weight. There is no fitted coefficient in the test.

**PROVED.** Its doubly interlaced zero-error count strictly favors nine for every $H\ge7$. Its doubly interlaced one-error count strictly favors nine for every $H\ge9$, under every choice of the corner at which to repair the error. Let $B_h=A_h(U)$ for the first comparison and $B_h=L_h(U)$ for the second, extending by zero at negative widths. At every width the signed advantage satisfies
$$
 D_H=\sum_{r\le H} w_r B_{H-r}
 \ \ge\ \frac3{64}B_{H-5}+
       \left(\frac{4897657}{84934656}-\frac3{64}\right)B_{H-6}.
$$
All the positive coefficients occur at stopping widths **five and six**. Denominator 27 wins at every later stopping width with $B_{H-r}>0$, and the complete sum still favors nine. This is a theorem about a literal part of the unrestricted comparisons. It leaves their complements free to have either sign.

## The test on four output words

For each of $(j,z)=(2,2),(3,14)$ read the four words from low bit upward. Stop at the first width $r$ where all four have accumulated $j$ ones, provided none passed $j$ before that point. They must form a nondegenerate low output plane. For a low word with ones at $i_1<\cdots<i_j$ define
$$
 K(w)=\sum_{l=1}^j2^{i_l}3^{j-l},\qquad u(w)=2^r+z-K(w).
$$
Require all $u(w)$ to belong to $[0,2^r)$ and to XOR to zero. Require the low raw XOR under the rival to be nonzero. The rival's raw word is $z'+3^{j'-j}(u-z)\bmod2^r$. Finally require the four *upper output words* to be distinct. For the zero-error test the full output XOR is zero; for the one-error test it has precisely one set bit. This error necessarily lies above the passing prefix. These rules specify two disjoint kinds of stop: failure by one map at a smaller width rules out its own later successful stop.

The inverse parity formula gives the full raw address as
$$
      u(w)+2^r\big(Q^{-1}(Y)-1\big)
$$
on the upper output $Y$. One can also obtain it by summing the contributions of the successive odd digits to the inverse branches. Thus all four surviving upper inverse maps are precisely $U^{-1}$. At a fixed valid low plane, the surviving high configurations contribute $24\,4^{-r}B_{H-r}$. In the one-error case a successful raw high quartet has four distinct addresses: any repeated pair in a zero raw XOR would make both pairs coincide and the output XOR vanish. The given distinct high output condition is automatic there.

To see interlacing, consider any four distinct low words forming a plane and four distinct high words forming a plane. A separating cut below their joining bit would require one direction with zero high part; a cut at or above it would require one direction with zero low part. Neither is possible. For a named one-bit repair, the other three distinct high output words force a distinct fourth word in their repaired XOR plane. Thus even a rectangle at the stopping width can generate only doubly interlaced successes in this test.

## Exact weights and why early stops win

Let $a_{j,r}$ count the unordered valid low output planes, ignoring the upper words. Then $w_r=24(a_{2,r}-a_{3,r})/4^r$. The finite-state inverse carry computation gives the ordinary generating functions
$$
\begin{aligned}
 \sum_r a_{2,r}t^r
 &= \frac{t^5(2-t^2+2t^3+6t^4-8t^5+4t^6-t^7)}{(1-t)^3},\\
 \sum_r a_{3,r}t^r
 &= \frac{t^7(16-42t+59t^2-52t^3+50t^4-59t^5
             +65t^6-42t^7+t^8+17t^9-6t^{10})}{(1-t)^5}.
\end{aligned}
$$
At $r=5,6$ the numbers are $(2,0),(6,0)$; at seven they are $(11,16)$. The strict inequality $a_{3,r}>a_{2,r}$ holds thereafter. Through 16 this follows by expansion. In the binomial basis $\binom{r-17}{i}$ the two count polynomials for $r\ge17$ have coefficients $(299,51,4)$ and $(4271,1592,427,76,7)$. Evaluation at $1/4$, including the 24 orderings, gives positive mass $32527/294912$ and negative mass $4470119/84934656$ before subtraction, with net $\sigma=4897657/84934656$. Here the two masses are the totals for the two candidate denominators. The finite $w_5,w_6$ are $3/64,9/256$.

For nondecreasing $B$, all the negative $w_r$ multiply terms at most $B_{H-6}$. This proves the lower bound. $L$ is nondecreasing by the [single-error freezing identity](RATIONAL-DOMINANCE-TENSOR.md). For $A$, the new Walsh block gives $E_{h+1}-E_h\ge1$ by its unit second moment and Cauchy–Schwarz; the increase of its degenerate contribution is $2^{-h}$. Here $A_2(U)>0$ and $L_4(U)=1536/4^4=6$; $L_1,L_2,L_3$ vanish. This proves the two sharp onset widths.

**Consequence for growth.** The 16-bit complete-edit certificate gives $\liminf E_h(U)/h\ge3657862929/1073741824$. Consequently the signed test has
$$
 \liminf D_H/H\ge0.19644048\ldots\quad\text{(zero errors)},\qquad
 \liminf D_H/H^2\ge0.09822024\ldots\quad\text{(one error)} .
$$
The second assertion uses the [positive window lower bound](INTERLACED-ONE-ERROR.md). Reproduce the coefficient with `groups([code(a,16) for a in range(65536)],0,-1)` in `rational_mixed_kernel.py`, forming `b=mixed_bins(g,g)` and `3*gram(b,b,65536)`. [Complete-edit kernel theorem](RATIONAL-DOMINANCE-TENSOR.md)

For $p=1$ or $2$, $B_h/h^p\to c$ if and only if $D_H/H^p\to\sigma c$. The forward implication is dominated convergence since the weights have finite absolute first moment and $B_h=O(h^p)$. Conversely $D_H=O(H^p)$ implies $B_H=O(H^p)$ by the positive lower bound. Summing the convolution to $H$ differs from $\sigma\sum_{h\le H}B_h$ by $O(H^p)$, since translating the sum by $r$ loses at most $r B_H$. Taking differences of the partial sums between $H$ and $(1\pm\epsilon)H$, then using monotonicity and sending $\epsilon$ to zero, gives the converse. The transported map is $Q(x+1)$. A canonical upper map exactly equal to unshifted $Q(x)$ at weight $j$ would require $0\le z-K(w)<2^r$. Already the smallest $K(w)$ is 5 for $j=2$ and 19 for $j=3$, exceeding the corresponding centers 2 and 14. This precise carry obstruction prevents using this transplantation alone to prove the native $11/6$.

## Finite certificate for the generating functions

The four ordered output bits have eight possible columns of even parity. Track the number $m$ of ones at each corner, and the carries for the two inverse maps. To decode the winner, start $a=z$; on a one subtract $3^{j-m-1}$, emit $a\bmod2$, then divide the remainder by two. For the rival clear its inverse denominator with $d=3^{\max(j-j',0)}$. Start $b=dz'$; on a one subtract $3^{\max(j,j')-m-1}$, emit $v=b\bmod2$, then set $b=(b-dv)/2$. These are exact divisions and the emitted low bits are the actual raw bits. Discard upon a winner XOR failure or excess weight. Remember a rival failure. At first attainment of all four weights $j$ accept just when the rival has failed and every winning carry is $-1$. The latter is exactly the condition on $u(w)$. Sorting the four corner states only identifies relabelings. Each transition still counts its labeled columns. Rival failure ensures a nondegenerate output plane; two coinciding words would force two coinciding pairs in both decodings.

There are at most $2j$ nonzero columns since each costs at least two ones. Between them all columns are zero. All carries stay in $[-32,42]$ by the displayed recursions. After six zeros, $a\in\{-1,0\}$ and $-d\le b\le0$, since the subtracted raw suffix is between $0$ and $d(2^6-1)$. In these ranges the zero-column updates have periods dividing two. An accumulated failure flag settles after at most one more cycle. Thus the generating matrix for any zero run followed by one nonzero column has denominator $1-t^2$ and numerator of degree at most 11. Summing over up to $2j$ such blocks gives denominator $(1-t^2)^{2j}$ and numerator of degree at most $22j$. The displayed rational formulas therefore follow by the first 75 coefficients of this finite recurrence (the proposed formulas times this denominator have degree below 75 too). A separate exhaustive pair-of-edges algorithm through width 14 counts the same coefficients. Run `python3 -B stop_series.py` and `python3 -B synchronized_stops.py 14` here. [Carry recurrence](stop_series.py) · [Independent edge-pair enumeration](synchronized_stops.py)

## How much of the observed unrestricted lead does this account for?

**FINITE-EXACT.** The signed entries below use the same $4^H$ normalization and the same weight for each retained triple as the full counts. At width 23 this single doubly interlaced family accounts for **85.1654%** of the observed zero-error lead and **62.5464%** of the one-error lead. In particular the full gap and the selected gap can be compared without choosing a scale factor.

| $H$ | Selected zero-error gap | Full zero-error gap | Selected one-error gap | Full one-error gap |
|---:|---:|---:|---:|---:|
| 16 | 1.832306 | 3.884448 | 7.540295 | 11.310233 |
| 19 | 2.462645 | 4.042946 | 13.551416 | 23.062395 |
| 21 | 2.883247 | 3.977090 | 18.613110 | 31.186546 |
| 22 | 3.093239 | 3.933342 | 21.459384 | 35.207384 |
| 23 | 3.304357 | 3.879928 | 24.514510 | 39.194140 |

For reproduction take the two integer coefficient sequences from `stop_series.py`. The raw zero-error counts for the common high code $U$ at widths 2 through 18 are
```text
64 512 2560 12800 64000 303104 1438720 6596096 29954560 134016512 595422208 2622354944 11456485888 49693062656 214272076288 919403336192 3928333628416
```
At zero and one bits they are 1 and 8. Obtain each row from the [sibling counter](sibling_strata.cpp) with `WIDTH 2 PREFIX --affine 1 1` and $\mathrm{PREFIX}=\min(7,\mathrm{WIDTH}-2)$. For either the individual code or the difference use $L_H=2+\sum_{j=1}^{H-1}E_j-E_H$ (the constant cancels in the difference). The unrestricted raw data are in the [geometric census](INTERLACED-CENSUS.md) and the [through-23 comparison](RATIONAL-SECTION.md). A direct full-address replay of selected cylinders at widths 7–10 gives signed **raw** zero-error gaps 1152, 19584, 133056, 681408 and one-error gaps 0, 0, 73728, 884736.

If the two unrestricted energies eventually have the same linear coefficient, the complement of this family must favor denominator 27 asymptotically. Writing the signed difference in favor of nine as $D_H^{\rm rest}$ gives $\limsup D_H^{\rm rest}/H\le-0.19644048\ldots$. At width 23 that complement still favors nine by 0.575571 normalized units. Equal leading coefficients remain an open hypothesis.
