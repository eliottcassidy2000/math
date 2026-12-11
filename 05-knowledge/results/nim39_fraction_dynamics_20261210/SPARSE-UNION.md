# The rational section maximizes a paired statistic plus a literal unweighted part of the Nim count

For $H\ge9$ let $E_H$ be the number of successful ordered four-heap triples divided by $4^H$. Write $F(x)=Q(c(x-z))$ with $c$ an arbitrary odd dyadic unit. Let $U_H(F)$ count, with the **same** normalization, successful ordered triples whose output plane is a nondegenerate two-odd rectangle at *some* cut $5\le r\le R=H-2$. Include every ordering and count each triple once even if more than one cut applies. Because $F$ is bijective, $U_H$ is an actual unsigned summand of $E_H$.

**PROVED.** Over all affine sections the scalar
$$
                         3J_{H-1,4}(F)+U_H(F)
$$
is maximized precisely at $(c,z)\equiv(1/9,2)$ and its raw complement $(-1/9,-3)$, modulo $(2^{H-1},2^{H-2})$. The entire runner-up class consists of the same slopes with the last retained intercept bit toggled. The exact gap to that class is
$$
             \frac{6[(R-4)\binom R2+1]}{4^R}.
$$
Here $3J$ is the paired fourth-moment contribution. Only $U_H$ is asserted to be a disjoint unweighted subcount. The equality of the ordinary unrestricted optimizer with this score's optimizer remains open after width 13. [Paired term and its sharp gap](NATIVE-RESIDUAL-SELECTOR.md) · [Original two-odd rectangle probability and affine symmetries](SPARSE-RECTANGLES.md)

## Removing all duplicate planes across cuts

Write $C_r=\binom r2$. A cut-$r$ rectangle has vertices $(u,Y),(v,Y),(u,Z),(v,Z)$ in low–high coordinates, where $u\ne v$ are $r$-bit words of weight two and $Y\ne Z$ have length $H-r$. Its three nonzero directions consist of one pure low mask, one pure high mask and their XOR. The former two are the unique pair with disjoint supports, so they keep these roles at every admissible cut. At $r>5$ this plane has an earlier cut exactly when the top bits of both $u,v$ are zero: then cut $r-1$ works. If the top bits differ the low direction requires that bit; if both equal one, neither prefix has yet accumulated two ones at any earlier cut.

At its first cut the ordered low pair therefore belongs to a graph $\Gamma_r$ on the $C_r$ words. This graph is complete at five. Later it has all edges incident to at least one of the $T=r-1$ words with top bit one. Consequently the numbers of ordered low pairs are
$$
    A_5=90,\qquad A_r=C_r(C_r-1)-C_{r-1}(C_{r-1}-1)=r(r-1)(r-2)\quad(r\ge6).
$$
The prescribed low and high directions give four ordered triples per unoriented plane; all orderings give 24. Thus the exact normalized volume of the entire tested union, irrespective of success, is
$$
 V_H=6\sum_{r=5}^R \frac{A_r}{4^r}(1-2^{r-H})
     \ \uparrow\ \frac{1909}{2304}=0.8285590\ldots .
$$
The limit is the geometric-series sum of the displayed polynomial. At $H=9$ this counts 7,710 unoriented planes, or 185,040 ordered triples. Even perfect success on every one of these rectangles contributes less than one normalized unit to the unrestricted energy, uniformly in width.

## Minimizing the failures on each first cut

For the inverse scale $c^{-1}=9$, the word with ones at $i<j$ has integer $A=3\cdot2^i+2^j$ and upper raw offset $\lfloor(z-A)/2^r\rfloor$, using $0\le z<2^r$. For any unordered pair of words with adjacent offsets, its contribution to $V_H-U_H$ is $12(1-\kappa_t)/4^r$, where $t=H-r$ and $\kappa_t=1/3+(2/3)4^{-(t-1)}$. Offsets two apart use $\kappa_{t-1}$. This follows by sampling the two high words independently; repeated high words always succeed, so their inclusion has no effect on failures. Equal offsets always succeed. [Exact two-offset law](SPARSE-RECTANGLES.md#exact-all-width-maximization-of-the-two-odd-rectangle-tensor)

**At every first cut the failure minimum is exactly $12(C_r-1)(1-\kappa_t)/4^r$.** Write $N=2^r$. The minimizing residues are precisely $0,1,2,3,4$ and $7N/8,\ldots,N-1$. At five this is the complete-graph rectangle theorem. At $r\ge6$:

* If $z<N/4$ the sole word with offset $-2$ is the top word with $A=5N/4$; all the other top words have offset $-1$. If $x$ old (top-free) words have offset zero, the number of adjacent-offset edges in $\Gamma_r$ is $C_r-1+(T-2)x$. Additional outer-bin losses are nonnegative. The minimum requires $x=0$, equivalently $z<5$.
* For $N/4\le z<N$ there are just two bins, offset zero and offset $-1$. Write $t_0,t_1$ for their numbers of top words and $o_0,o_1$ for their numbers of old words. The top word at $5N/4$ belongs to bin one. Also $o_0\ge\binom{r-3}2$, since every word with both ones among the lowest $r-3$ positions has $A\le5N/32$. If $t_0=0$, at least $T\binom{r-3}2>C_r-1$ edges cross for every $r\ge6$. Otherwise $t_0t_1\ge T-1$ and $t_0o_1+t_1o_0\ge o_0+o_1$. Equality in their sum requires $t_1=1$ and $o_1=0$ since $o_0>0$ and $T\ge5$. This occurs precisely at $z\ge7N/8$, where only the largest word is in bin one.

In particular $z=2$ minimizes all the genuine first-cut losses simultaneously. Their sum satisfies
$$
       V_H-U_H(F_2)
         =12\sum_{r=5}^R\frac{C_r-1}{4^r}(1-\kappa_{H-r})
         <8\sum_{r=5}^{\infty}\frac{C_r-1}{4^r}
         =\frac{97}{864}.
$$
At slope nine in inverse coordinates the simultaneous minimizers are the nine residues $-4,-3,\ldots,4\bmod2^R$: a low winning residue at width five must extend with zero bits and a high winning residue must extend with ones. Outside the four-bit paired maximizing classes, $3J$ loses at least $9/32$, and the greatest possible gain on $U_H$ is less than $97/864$, giving a gap greater than $73/432$. Inside a paired class, complementing raw addresses if necessary and removing the harmless top-bit shear permits using $c^{-1}=9$ and $z=2\bmod16$. Exactly one of the nine residues is then possible. This proves the maximizer assertion.

## The runner-up and two tests of transferring the ranking

Within the positive paired class, at the first wrong cut $r$ one has $z=2^{r-1}+2\bmod2^r$. All $r-1$ top words and exactly one old word (positions $r-3,r-2$) have $A>z$. At $r\ge6$ there are $(r-1)(C_r-r)$ crossing edges in the first-cut graph. The excess over its optimum is $D_r=(r-4)C_r+1$; on the complete first graph $D_5=16$. The positive quantity $D_r/4^r$ decreases strictly from five onward. Indeed $4D_5>D_6$, and $4D_r-D_{r+1}=r(3r^2-18r+19)/2+3>0$ for $r\ge6$. The first wrong cut costs $12(1-\kappa_{H-r})D_r/4^r\ge6D_r/4^r$. Later cuts cannot give back this loss. Only the last-bit flip at $r=R$ attains $6D_R/4^R$, which is already below $73/432$ at $R=7$. This proves the exact runner-up.

The earlier score that averages *per-cut probabilities* has the same unique runner-up and a different gap:
$$
      \frac{(R-1)(C_R-R-1)}{(H-6)C_R^2}\ \sim\ \frac2{H^2}.
$$
On its full cut graph the excess of the first bad cut before averaging is $2(1-\kappa_{H-r})B(r)$, with $B(r)=(r-1)(C_r-r-1)/C_r^2=2(r^2-3r-2)/(r^2(r-1))$. Here $B(r)$ decreases for integer $r\ge6$ (the numerator of the positive forward difference has the sign of $r^3-4r^2-11r-2$). Also $5B(5)/4=1/5>B(6)$. An earlier wrong cut has $2(1-\kappa_t)\ge5/4$, while the last has factor one. The wrong paired class bound $129/800$ again exceeds this runner-up gap.

**FINITE-EXACT obstruction to monotone transfer.** At $H=9$ use slope $1/9$ throughout. All rows below have the same maximal value of $3J$. The literal subcount ranks $z=18$ above $50$ by $129/8192$; the unrestricted count ranks them in the opposite order. For the mean-of-cuts score, $z=114$ ranks above $34$ despite its lower unrestricted count.

| $z$ | First-cut loss $V_H-U_H$ | Unrestricted successful ordered triples |
|---:|---:|---:|
| 18 | $1035/4096$ | 6,877,376 |
| 50 | $2199/8192$ | 6,903,488 |

The means of the rectangle probabilities are $12973/15680$ at 114 and $61073/78400$ at 34, while their unrestricted counts are 6,904,256 and 7,068,608 respectively. These reversals disprove order preservation even inside the paired maximizing congruence. They leave open whether the maximizing intercept itself also maximizes the full energy.

For a direct nine-bit replay, take each of these four inverse intercepts, $c=9^{-1}\bmod512$, and form the actual table $F(x)=Q_9(c(x-z))$. Its unrestricted numerator is the sum, over $d$, of the squared bucket counts of $F(x)\oplus F(x\oplus d)$. The [selected C++ evaluator](SECTION-SEARCH.md) computes these integers on the canonical representatives. For the first-cut losses enumerate the at most 21 two-odd words per cut at $r=5,6,7$ and sum the displayed loss over unordered eligible pairs. The complete-graph means use all pairs at every cut.
