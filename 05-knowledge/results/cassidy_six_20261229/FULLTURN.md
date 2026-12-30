# A 6.3 moment covers a full turn with arbitrarily small loss

**PROVED using the large-site argument, the concurrent averaging step and classical exponent pairs.** In the notation of [SITES](SITES.md), for all $V\ge1$,
$$
 \boxed{\displaystyle
  m\ll_{c,\epsilon} M^\epsilon(\sqrt M V^{-2}+T V^{-63/10}).}       \tag{1}
$$
For the disk at $R=M^{41/40}$ this decreases the exponent in the smoothed fourteen-count error to **$1537/800=1.92125$** plus epsilon. At order $2\pi$ on the original shell grid it gives $O_\epsilon(X^{1/2+\epsilon})$ for every positive epsilon. The $160$th moment budget in the middle and Hardy's conjecture are **OPEN**.

The [concurrent 6.242 proof](../../../research/torus-hardy-sites.md) averages the small differences down to the spacing scale and uses the final pair of bins. Here we include the small differences in the **first run** and split the central bin when the last heavy side is upper. This reduces the total excess mass allowed in the scale argument from $4\alpha$ to $2\alpha$. We also change the estimate for the large reciprocal phases.

## Reciprocal estimate

As before $D=V^4$ and $\sqrt M=D^a$. Take $S_0=1.075$ and $B=3.48$. The desired length of one interval is $D^{a+S_0}$. For the multiscale part take $1.73\le a\le1/(8\eta)$ with $\eta>0$ fixed and small. Use the [Gram inequality and Poisson transformation](SITES.md#1-the-local-inequality) on that interval. It suffices to show for each dyadic reciprocal block $L$ that the normalized average there satisfies $|U_L|\ll D^{-\alpha/2}\sqrt{\log D}$, with the following choices for $D^{\gamma_-}\ll L\ll D^{\gamma_+}$.

| $\gamma_-$ | $\gamma_+$ | $\alpha$ |
|---:|---:|---:|
| .998 | 1.054 | .055 |
| 1.054 | 1.0697 | .0699 |
| 1.0697 | 1.0739 | .074 |
| 1.0739 | 1.075 | .0751 |

Indeed $\sqrt L D^{-\alpha/2}\ll D^{1/2-1/20000}$ throughout. All dyadic blocks will use the same regular subset of sites.

Write $F=|A|/L$ for phase $A/\ell$ on $[L,2L)$. For every interval $I$ in this range,
$$
 \frac1L\left|\sum_{\ell\in I}e(A/\ell)\right|\ll
 \begin{cases}
  1& F\le 1,\\
  F^{-1}&1\le F\le L^{1/2},\\
  D^{-2\alpha}&L^{1/2}\le F\ll D^{B-\gamma_-}.
 \end{cases}                                                       \tag{2}
$$
Use the [first derivative argument](../../../research/torus-hardy-sites.md#setup-and-reciprocal-estimates) in the second line. In the last line through $F\le L^{3/2}$ the second derivative bound costs $O(L^{-1/4})$. Above that use the exponent pair $(1/9,13/18)$. Starting at $(0,1)$ apply the [classical van der Corput processes, Propositions 5.5, 5.8 and 5.9](https://teorth.github.io/expdb/blueprint/exponent-pairs-chapter.html) in order $B,A,A,B,A$ to obtain
$$
 (1/2,1/2),\quad (1/6,2/3),\quad (1/14,11/14),\quad
 (2/7,4/7),\quad (1/9,13/18).
$$
The phase is exactly the model with derivative $u^{-2}$ after conjugation if necessary, $u=\ell/L$, with parameter $F\ge L$. The normalized estimate is
$$
 L^{-1}(F/L)^{1/9} L^{13/18}D^{o(1)}
      = F^{1/9}L^{-7/18}D^{o(1)}
      \le D^{-(4.5\gamma_--B)/9+o(1)}
$$
up to constants. Both $\gamma_-/4$ and $(4.5\gamma_--B)/9$ strictly exceed $2\alpha$ in each row. This proves (2), with partial summation for bounded variation weights.

## Which adjacent intervals may be grouped?

Use the [regularization in SITES](SITES.md#3-scales-and-regularization) with bottom region $[-a,B-a-S_0]$ and $2r$ equal bins in $[B-a-S_0,a+S_0]$, taking
$$
             r=\lceil(2a+2S_0-B)/1.5\rceil,\qquad
             h=(2a+2S_0-B)/(2r).
$$
Here $1/2\le h\le3/4$ since $2a+2S_0-B\ge2.13$. The bins have indices $0,\ldots,2r-1$. Include the two additional boundaries $B/2-\alpha,B/2+\alpha$ for **each** table row before regularization. In particular $B/2$ is the boundary between bins $r-1$ and $r$. All scales in this section are exponents of $D$. If the original count exceeds $D^{a-1/2}$, after regularization the total mass is at least $a-1/2-o(1)$. As in SITES, mass is the log to base $D$ of the number of occupied descendants per parent. It is additive and bounded by interval length plus $o(1)$.

Here is the rule used below. Choose a contiguous scale interval $I$ with mass at least $\alpha$. It may start at $-a$ and include the whole bottom region. For every scale in $I$ above that region suppose we can select an interval of mass at least $2\alpha$ for the second difference so that the **sum** of the two difference exponents lies in $[B-3h,B]$. The intervals use only the prescribed boundaries. Then $U_L$ has the required saving.

For clarity, apply [the first Cauchy–Schwarz step](SITES.md#4-which-scales-suffice) on $I$ to obtain pairs $x,x'$ inside its parent. If $I$ excludes the bottom region, the probability of falling below its lower scale is $O(D^{-\alpha})$ by equal populations of occupied descendants. If it starts at $-a$, a pair in the bottom region has first phase numerator $(x-x')(x+x'-2y)/4$. Where the weights can contribute, $F\asymp D^a|x-x'|\ll D^{B-S_0}$. For fixed $x,y$, the number of possible $x'$ with $F\le Z$, $Z\ge1$, is $O_c(Z)$ by spacing. The parent now has at least $D^\alpha$ sites, even if the bottom region alone has smaller mass. Average (2) over the close pairs before discarding them, summing dyadically through $L^{1/2}$ as in the [concurrent averaging step](../../../research/torus-hardy-sites.md#one-averaged-estimate-at-the-bottom). This costs $O(D^{-\alpha}\log D)$, including $x=x'$. The remaining bottom pairs cost $O(D^{-2\alpha})$ by (2).

For a pair in the upper part of $I$, choose the stipulated second interval depending on $x,x'$ and use Cauchy–Schwarz again, now over the parent of $y$ and $\ell$. Except for probability $O(D^{-2\alpha})$, the new numerator $|(x-x')(y-y')|/2$ gives
$$
      D^{B-3h-S_0}\ll F\ll D^{B-\gamma_-}.
$$
The lower exponent is at least $0.155>2\alpha$. Thus (2) costs $O(D^{-2\alpha})$ even if $F<L^{1/2}$. Take the inner square root, then the outer one. This proves the rule, allowing fixed factors on boundary differences. The bottom-only case also works.

## Saving the two endpoint charges

Call a bin heavy if it has mass at least $2\alpha$. A bin of index $i$ can use a heavy partner $j$ when $i+j=2r-2$ or $2r-3$, by the exact endpoints in [the reflected calculation](SITES.md#4-which-scales-suffice). Suppose the rule never applies. Then a consecutive run of bins with such partners has combined mass less than $\alpha$. If this run starts at bin zero, its mass **together with the bottom** is less than $\alpha$ by the same rule.

Set aside the top bin and the central bin $r-1$. Pair each lower $i=0,\ldots,r-2$ with $2r-2-i$. No pair has two heavy sides. Write its type as $E$ if empty of heavy sides, $L$ if lower heavy and $U$ if upper heavy. There is no adjacent $LU$ by the second partner sum. Let $e$ count empty pairs. In each block between empties the nonempty types are a run of $U$ followed by a run of $L$, either possibly absent. For each run the opposite bins cost less than $\alpha$ together. The first run includes the bottom in that cost if the word starts with $U$. Otherwise charge $\alpha$ separately for the bottom.

The central bin cannot be heavy because it is its own partner. Its **extra** cost depends on the last pair.

* For last type $E$ use $2\alpha$.
* For last type $L$ append the central bin to the opposite run, since it abuts bin $r$ and has the heavy partner $r-2$. This adds zero.
* For last type $U$ put $d=\max(0,h-\operatorname{mass}(\text{bin }r))$. The extra cost is at most **$\alpha+d+o(1)$**. Indeed let $m_0$ be the central mass. If $m_0\le\alpha+d$ this is immediate. Otherwise the central bin together with the first $\alpha$ of bin $r$ has mass at least $m_0+\alpha-d-o(1)$. If this is less than $2\alpha$, we again have the claimed bound. If it is at least $2\alpha$, use that whole interval as the second choice for the central portion $[B/2-h,B/2-\alpha]$. The sums range from $B-2h$ to $B$. Append that portion to the last opposite run ending at $r-2$, including the bottom if that run started at zero. The rule gives combined mass less than $\alpha$. The unappended central tail has length $\alpha$ and costs at most $\alpha+o(1)$. Finally $d$ is paid by the shortfall in the heavy bin $r$, whose mass is $h-d+o(1)$.

In units of $\alpha$ the run count plus these endpoint charges, after using the shortfall, is at most $2e+2$. Indeed use two places per block of the $e+1$ blocks, allowing empty end blocks. If the first type is $L$ it uses just one run in its block, leaving a place for the bottom. If it is $E$ the initial block is empty. A terminal $U$ uses only one run in its block and a terminal $E$ leaves the final block empty. If there is just one block, the forbidden $LU$ ensures these charges still fit. More explicitly, the three nonempty one-block possibilities are all $U$, all $L$, or $U$ followed by $L$, each costing at most two units.

Thus the entire mass including the bottom is at most
$$
 h+(r-1-e)h+4e\alpha+(2e+2)\alpha+o(1)
 \le rh+2\alpha+o(1)
 = a+S_0-B/2+2\alpha+o(1)<a-1/2-o(1).
$$
Here $h>6\alpha$ and the strict margin in the last comparison is at least $0.0148$. This contradiction proves the required block savings.

## Integration

Restore the site count as in [Section 6](SITES.md#6-restoring-the-full-range). For $a<1.73$ the fixed derivative estimate with $k=5$ suffices because $1.73/28+S_0(57/140)<1/2$. For $V<M^\eta$ pay $V^{0.3}$ in the sixth-moment count. The resulting power in (1) is $2+4S_0=6.3$.

For $p=2q\ge8$ and $Q=R/M\ge1$, the [same height sum](BUDGET.md) gives
$$
 \frac{\sqrt M}R\int_R^{2R}|S_M(t)|^p\,dt
 \ll_{p,\epsilon}R^\epsilon\big(Q^{q-3.15}+M^{-1/2}Q^{q-2}\big).
$$
At $p=160$ this applies also to the normalized remainder after all thirteen cancellations with the common smooth average, since the transfer uses only the positive bound. At $R=M^{41/40}$ the first term dominates and gives $76.85/40=1537/800$. The high-frequency cutoff in [the enlarged ratio test](SHIFTS.md) may therefore be taken as $b=1-\beta/76.86$, with slack because $76.85<76.86$.

For both the full disk band sum and the original adjacent-shell grid the upper bound for $2\le p\le6.4$ becomes
$$
             O_{p,\epsilon}\left(R^{1+(25/399)(p-6.3)_++\epsilon}\right).
$$
Indeed use the [band summation](../../../research/torus-hardy-sites.md#untrimmed-moments-across-all-bands) and the [grid summation](BUDGET.md#the-moment-measured-on-a-full-turn), replacing the two competing powers by $V^{-6.3}$ and $R^{5/114}V^{-7}$ from $k=5$. These meet at $V=R^{25/399}$. The first term in the count remains harmless by $(6.4-3)27/208<1/2$. This proves the full-turn assertion since $2\pi<6.3$. With the fixed allowance $\beta$ this covers $2\le p<6.3+(399/25)\beta$.

**FINITE-EXACT.** Run `python3 -B turn.py | diff -u turn.out -`. The [output](turn.out) includes every rational margin and a probe of the endpoint accounting through twelve pairs. The argument for arbitrary numbers of pairs is above.
