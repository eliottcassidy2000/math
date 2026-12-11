# The random dyadic benchmark for losing planes has an exact variance

Every Collatz parity code in this packet preserves dyadic distance. This alone forces more four-coin planes to survive than the top-bit examples account for. A random automorphism of the binary prefix tree gives a benchmark in which the same terminal pairwise agreement that determines the four-coin game also determines the survival probability of a specified plane. [Four-coin value formula](FOUR-COINS.md) · [Ordinary Collatz upper bound](PARITY-ENERGY.md)

Let $N=2^h$ and, for a permutation $F$ on the binary addresses, put
$$
 p_h(F)=\Pr(F(x)\oplus F(y)\oplus F(z)\oplus F(x\oplus y\oplus z)=0)
$$
under independent uniform $x,y,z$. This count includes degeneracies. Write $e_h=3/N-2/N^2$ for the probability that the four addresses are not all distinct.

**PROVED.** Every dyadic isometry satisfies $p_h(F)\ge(h+2)/N$ for $h\ge2$. Write the test as a collision between two independent values of $F(x)\oplus F(x\oplus d)$ conditional on a uniform difference $d$. For $d=0$ it always succeeds. At valuation $v_2(d)=j$ there are exactly $N/2^{j+1}$ eligible output differences by the isometry property. By Cauchy–Schwarz the collision probability is at least $2^{j+1}/N$. There are $N/2^{j+1}$ inputs $d$ of that valuation, giving a contribution $1/N$ per level to $p_h$. At $j=0$, every derivative count is a multiple of four: $x,x\oplus d,x\oplus N/2,x\oplus d\oplus N/2$ give the same output difference, since every dyadic isometry commutes with the top-bit flip. Consequently at most $N/4$ output differences occur there, improving this level by one more $1/N$. Subtract $e_h$ and divide by $1-e_h$ for the bound on uniformly sampled distinct affine planes. This also holds for every ordinary-affine input section of the Collatz code.

**PROVED.** Choose a Haar-random binary tree automorphism by making the two-child swaps at each node independent fair bits; use its compatible restrictions at every depth. Then
$$
 \mathbb E p_h=\frac{3(h-1)}{2^h}+\frac4{4^h},\qquad
 2^h p_h-3(h-1)-4/2^h\longrightarrow M_\infty
$$
almost surely and in mean square, with $\mathbb E M_\infty=0$ and $\operatorname{Var}M_\infty=32/7$.

For an individual plane $P$, let $r=1+\max_{x\ne y\in P}v_2(x-y)$. At a level $j<r$ all residue classes of the four points have even multiplicity, since they have zero XOR and have not all separated. The swap bits therefore cancel. At each $r\le j<h$ four independent node bits enter, yielding one independent parity constraint. The survival probability of this plane is $2^{-(h-r)}$. This gives the same $r$ that controls negation of the low bits in the Welter value, now for a geometric probability.

For the mean and variance, write any compatible lift as
$$
 F_{h+1}(x+Nb)=F_h(x)+N\big(b\oplus c_h(x)\big),\qquad 0\le x<N.
$$
Let $\mathcal S_h$ be the set of unordered surviving planes at depth $h$. Each contributes 24 triples, whereas a degenerate triple automatically survives after any lift. Counting upper-bit extensions gives the exact deterministic identity
$$
 p_{h+1}=\tfrac12(p_h+e_h)
         +\frac{12}{N^3}\sum_{P\in\mathcal S_h}(-1)^{\sum_{x\in P}c_h(x)} .
$$
In the random model the characters in the last sum are centered and pairwise orthogonal conditional on $F_h$, since distinct planes have distinct subsets of node bits. The initial value $p_0=1$ and the mean recursion yield the displayed expectation. Therefore $M_h=N(p_h-\mathbb E p_h)$ is a martingale. Its conditional increment variance is
$$
 \frac{576|\mathcal S_h|}{N^4}=\frac{24(p_h-e_h)}N .
$$
The sum of its expected increment variances over $h\ge1$ equals
$\sum_{h\ge1}(72(h-2)/4^h+144/8^h)=32/7$. The $L^2$ martingale convergence theorem gives both claims.

**OPEN for classical Collatz.** For the deterministic code $c_h(x)=T^h(x)\bmod2$ on the low representatives. Proving that the cumulative signed-plane contributions $\sum_{j<h}(24/2^{2j})\sum_{P\in\mathcal S_j}(-1)^{\sum_{x\in P}c_j(x)}$ are $o(h)$ would give $p_h\sim3h/2^h$. The identity specifies both the cancellations required and the exact next parity bit on which to test them. The proven lower bound and the exponential upper bounds for the arithmetic map leave room between these rates. The random result supplies a baseline, without making an independence assumption about Collatz.

Reproduce the arithmetic counts with `section_search --ordinary 1 21` after compiling the program as in [the exhaustive search note](SECTION-SEARCH.md). The ordinary mode evaluates the single native code at each depth; the all-section maximum is a separate, substantially larger computation.

## Forecasts frozen with depths 12 and 20 available

**OPEN; numerical forecasts.** Before reading the full 13-bit section census and the 21-bit ordinary count, the completed section maxima at 10, 11 and 12 are $36,334,528$, $170,877,632$ and $788,499,904$ in unnormalized units. The ordinary centered quantities $2^hp_h-3(h-1)-4/2^h$ at depths 16 through 20 are approximately $3.03551,3.66410,4.31333,4.97239,5.63464$. These are two different experiments.

* I predict the 13-bit section maximum will lie between $3.49$ and $3.70$ billion, with exactly one maximizing equivalence class. I also predict that at least one maximizing ordinary-affine input section will reduce to a 12-bit maximizer. The complete orbit search can decide all three assertions.
* I predict the next ordinary centered increment will lie in $(0.64,0.70)$. The stronger proposed asymptotic $2^hp_h/h\to11/3$ extrapolates the late observed slope. A persistent nonzero centered increment would separate the native clock from the random-tree coefficient 3; one more tick cannot decide the limit.
* A mechanism worth testing is whether the excess comes from one bounded collection of low-bit difference classes or accumulates across valuations. For a fixed depth the derivative histogram can be stratified by $v_2(d)$ without changing the observable. Long-term constants need estimates on these strata that are uniform in the depth.

## A section upper bound forces more planes to survive on larger boards

**PROVED.** For the classical code let $M_l$ be the maximum raw survival probability over the width-$l$ ordinary-affine input sections in the search. If $M_l\le C2^{-\delta l}$ for $0\le\delta<1$, then
$$
     2^h p_h\ \ge\ \frac{3}{2-\delta}h-O_{C,\delta}(1).
$$
In particular the completed 12-bit section bound gives a coefficient greater than $2.05$. Retaining the [slope state](SLOPE-TRANSFER.md) raises that lower coefficient to $3/(2-0.57158748885)>2.100$. The trivial section bound $M_l\le1$ already gives $3h/2-O(1)$ for *any* dyadic isometry, by using its own induced sections. These lower bounds concern raw probabilities; conditioning on nondegenerate planes changes the numerator $2^hp_h$ by only $O(1)$.

For a nonzero high direction $d$ of valuation $k$, count all ordered basepoints $x,y$ with equal derivatives $F(x)\oplus F(x\oplus d)=F(y)\oplus F(y\oplus d)$. Sum these counts over $d$ at level $k$, calling the result $T_k$. Define $W_k$ by further requiring $x\equiv y\bmod2^k$. Cauchy–Schwarz over the $N/2^{k+1}$ allowable output differences gives $T_k\ge N^2$, as in the first bound. In $T_k-W_k$, the other two directions $x\oplus y$ and $x\oplus y\oplus d$ both have valuation strictly smaller than $k$. Every nondegenerate binary plane has exactly one direction of strictly largest valuation; the other two have equal smaller valuation. Thus each successful nondegenerate plane occurs eight times in $\sum_k(T_k-W_k)$ instead of the usual 24. In particular
$$
    Np_h=Ne_h+\frac3{N^2}\sum_{k=0}^{h-1}(T_k-W_k).
$$

Within a fixed low-$k$ prefix there are at most $(N/2^k)^3 M_{h-k}$ successful triples, even after removing the requirement that the rescaled direction be odd. The section of a Collatz itinerary on such a prefix is $Q_{h-k}(ax+b)$ with an odd $a$, as follows by composing its fixed branches. There are $2^k$ prefixes. Hence $W_k/N^2\le C\,2^{(1-\delta)h-(2-\delta)k}$. Sum over the integer levels $k\ge (1-\delta)h/(2-\delta)$; the subtracted terms form a bounded geometric sum and there are $h/(2-\delta)+O(1)$ levels. Discarding the other nonnegative terms proves the result.

For comparison the exact random-tree mean at a single valuation is
$$
          \mathbb E[T_k/N^2]=1+(h-1-k)/2^k.
$$
For each fixed $d$ of valuation $k$, write the other direction as $e=x\oplus y$. The two degenerate choices are automatic. The $N(1-2^{-k})$ choices at a smaller valuation survive with probability $2^{k+1}/N$. Each larger valuation $j$ can be the valuation of either $e$ or $e\oplus d$, with $N/2^{j+1}$ choices in each case and survival probability $2^{j+1}/N$. Summing and then counting the choices of $d$ gives the formula. For native data, `section_search --strata 10 16` reports the exact integers $T_k$ in ascending order, excluding the zero direction. This yields a test of the proposed source of excess without assuming the direction outputs are independent.

## Score of the ordinary 21-bit forecast

**FINITE-EXACT.** At 21 bits the native count is $291,563,760,471,488$ out of $2^{63}$ ordered triples. Write $A_h=2^hp_h-3(h-1)-4/2^h$. The measured increment $A_{21}-A_{20}=0.65928125\ldots$ falls inside the frozen interval $(0.64,0.70)$. The formula $2^hp_h/h\to11/3$ remains open.

| $h$ | Successful ordered triples | $2^hp_h$ | $A_h$ |
|---:|---:|---:|---:|
| 16 | 206,311,185,856 | 48.035566 | 3.035505 |
| 17 | 887,583,009,728 | 51.664131 | 3.664100 |
| 18 | 3,801,103,840,192 | 55.313341 | 4.313326 |
| 19 | 16,210,209,530,816 | 58.972399 | 4.972391 |
| 20 | 68,867,519,932,864 | 62.634645 | 5.634641 |
| 21 | 291,563,760,471,488 | 66.293924 | 6.293922 |
| 22 | 1,230,547,687,321,792 | 69.948538 | 6.948537 |
| 23 | 5,179,280,452,511,936 | 73.602002 | 7.602002 |
| 24 | 21,746,524,840,156,864 | 77.259176 | 8.259176 |

The ordinary difference-valuation census through 16 bits also gives a first answer about the source of excess. At $h=16$, odd differences contribute $1.39377$ above the Haar expectation, out of a total excess of $3.03551$. Valuations $k=3,4,5,6$ contribute $0.4110,0.3579,0.2705,0.1890$, respectively. Between depths 10 and 16 the odd-difference contribution rises from $-0.1670$ to $1.3938$. Thus the observed drift already involves several scales. This finite decomposition leaves open which scales contribute to a limiting slope.

**OPEN; second forecast.** Before testing the ordinary 22- and 23-bit valuation tables, I predict both successive centered increments lie between $0.62$ and $0.71$. I predict the odd-difference stratum alone contributes between 38% and 50% of the native excess $A_{23}$. The observed 16-bit share is about 46%. The fixed-mask derivative results explain strong deviations in specific directions; they do not prescribe this sign or share after averaging over all odd directions. [Individual derivatives](INVERSE-DERIVATIVES.md)

**FINITE-EXACT, first leg of the second forecast.** At 22 bits the centered increment is $0.65461472785\ldots$. The odd-difference excess is $3.10401135418\ldots$, or $44.67\%$ of the total excess. The forecast for 23 bits was recorded before this observation.

**FINITE-EXACT, blind affine forecast.** All 2,097,152 width-13 representatives gave one maximizing orbit, with numerator 3,582,703,040, and its reduction wins at width twelve. The magnitude, uniqueness and parent clauses of the frozen affine forecast all hold. This search varied the input affine map, independently of the ordinary 23-bit valuation experiment. [Complete census](SECTION-SEARCH.md)


## A growing band of high differences contributes its minimum energy

**PROVED.** Let $T_{h,k}$ be the raw native count at valuation $k$, put $N=2^h$, and let $1\le L<h$. If all odd-affine input sections have survival probability $O(2^{-\delta t})$ at every width $t$, then
$$
 0\le\sum_{t=1}^L\left(\frac{T_{h,h-t}}{N^2}-1\right)
    \ll \frac{2^{(3-\delta)L}}{h-L}.
$$
In particular the *total* excess over the minimum in the last $L=\lfloor0.41\log_2 h\rfloor$ valuation levels tends to zero. This uses the proved uniform exponent $\delta=0.57158748885$. More generally any fixed coefficient less than $1/(3-\delta)$ works. At a fixed distance $t$ from the top the rate is $O_t(1/h)$. For the penultimate level the error is exactly the square of a signed Walsh coefficient after normalization. [Exact penultimate count](PENULTIMATE.md) These conclusions concern a moving band at the high end of the input differences. They leave the asymptotic slope of the full energy open. [Uniform section exponent](SLOPE-TRANSFER.md)

To see the gain from combining the two bounds, put $k=h-t$. At a uniform low prefix $a$ the high section is $F(z)=Q_t(Az+b)$ with $A=3^{m_k(a)}$ and $b=T^k(a)$. Write $D_F$ for its odd-input, odd-output derivative matrix, with each row normalized to a probability distribution. For the actual law $\mu$ of these section parameters the native matrix in this stratum is $B=\mathbb E_\mu D_F$, so $T_{h,k}/N^2=\|B\|_{\rm F}^2$. For the independent uniform law $\nu$ on $\langle3\rangle\times\mathbb Z/2^t$ the corresponding average is the matrix $\Pi$ with every entry $1/2^{t-1}$. The section mixing theorem gives $d_{\rm TV}(\mu,\nu)\ll 2^t/\sqrt{k}$. [Canonical section law and averaging identity](SECTION-LIMIT.md)

The squared Frobenius norm of each $D_F$ is at most the full energy of its section, at most $C2^{(1-\delta)t}$ by hypothesis. The triangle inequality against the signed measure $\mu-\nu$ now gives
$$
 \|B-\Pi\|_{\rm F}
 \le 2d_{\rm TV}(\mu,\nu)\sup_F\|D_F\|_{\rm F}
 \ll 2^{(3-\delta)t/2}/\sqrt{k}.
$$
Since $B$ has unit row sums, $\langle B-\Pi,\Pi\rangle=0$ and $\|\Pi\|_{\rm F}^2=1$. Squaring and summing the geometric series proves the claim. The random-tree mean on the same band is $L+O(L2^{L-h})$, so even the total difference from that random-tree mean tends to zero for the choice of $L$ above.

## The complete native 23-bit holdout

**FINITE-EXACT.** Among all $2^{69}$ ordered triples there were **5,179,280,452,511,936** successes. The centered increment $A_{23}-A_{22}$ was $0.6534648981$ with a frozen interval of $(0.62,0.71)$. The odd stratum contributed $3.3889143708$ above its random-tree mean of 23, or **44.5792%** of the total excess, with a frozen interval of 38–50%. Both clauses held. The six lowest valuation levels together accounted for 82.57% of the excess, compared with 82.68% at width 22. Within those six the contribution is nonmonotone. Valuation three alone contributed 0.75363, more than the 0.71108 at valuation one. The limit $E_h/h\to11/3$ remains open.

Both integer implementations produced byte-identical output, SHA-256 `7b8c46d4dfd7ded0a980ed44ddd40d723dad751bfaeed2b3e89a21a2ed5a1e0f` for the full output line including its newline. The CPU implementation uses the derivative tables of the two width-22 children and their inner product. The Metal implementation directly enumerates native derivatives on the 23-bit parent. Both use the exact top-bit flip symmetry. The raw stratum counts below are in increasing order of input difference valuation, excluding the zero direction, which contributes $2^{46}$. The two coordinates immediately below the top also follow individually from the lower-cost [signed penultimate checksum](PENULTIMATE.md) and [three-square checksum](THIRD-SHELL.md).

```text
1856954764486656 859278511224576 441906865672960 290526758756096 194952305687296 142795987428864 112525162478080 96623677067776 86141361143040 80674600813824 77808153514240 76259196118016 75339250267648 74638029851136 73902022488576 73115908816896 72153077105664 71282851771904 70557916901120 70368979077376 70368831332224 70368752152640 70368744177664
```

From this directory, compile and reproduce either count with the following commands. Omit any sampling or chunk options to cover the full board.

```sh
c++ -O3 -std=c++17 -pthread sibling_strata.cpp -o /tmp/cc-sibling-strata
/tmp/cc-sibling-strata 23 3 8
xcrun clang++ -O3 -std=c++17 -fobjc-arc -framework Metal -framework Foundation metal_strata.mm -o /tmp/cc-metal-strata
/tmp/cc-metal-strata 23 11
```

## The complete native 24-bit holdout

**FINITE-EXACT.** Among all $2^{72}$ ordered triples there were **21,746,524,840,156,864** successes. The normalized energy was 77.2591762660 and its last increment was 3.6571742261. The centered increment was **0.6571744645** against the frozen interval $(0.62,0.68)$. Odd input differences contributed 3.6754089810 of the total excess 8.2591760276, a share of **44.500916%** against $(43,46)$ percent. Both frozen clauses held. [Pre-pull prediction](SECOND-BLIND-PREDICTIONS.md)

The previously predicted second and third strata from the top agree independently with the full census, at 281,475,005,183,552 and 281,475,192,849,280. The top stratum and zero direction each contribute $4^{24}$. Adding the zero direction to all strata gives the full total. The census used the Metal implementation, compiled as above and run as `/tmp/cc-metal-strata 24 12`. The SHA-256 of its complete output line including the newline is `943a513fd60b304fb62b5c71db11bd53ac3d478d9def4999427633a2fc43a066`. The strata below run from odd direction upwards.

```text
7789935098381312 3603892471051520 1847634285283072 1210898402808064 808803467288832 588863196201984 460465510721024 392712617397760 348464852278016 325259067633920 313286988027648 306706955267072 302897043295232 300826193000448 298192588356608 294955203014144 291511543821312 287582904829440 284313518275840 281947415854080 281475365915392 281475192849280 281475005183552 281474976710656
```

The exact normalized count of the fixed single output error $2^{23}$ is 307620605936541/4398046511104 at every width from 24 on. Summing the single-error identity gives $2^{24}\Pr[\operatorname{wt}(D_{24})=1]/24^2=1.2620233704$. Conditional on exactly one wrong bit, it lies in the first twelve positions with probability 0.1761281016. These values can be compared with the conjectured $11/6$ and the conditional limit $1/4$, respectively. Reproduce the low-width totals with `section_search --ordinary 1 15`, followed by the high-width totals in this table. The sibling identity gives $E_{23}(Q(3x+2))=69.3822491381$ using the complete odd stratum. [One-error identities](RATIONAL-DOMINANCE-TENSOR.md) · [Sibling identity](SIBLING-ENERGY.md)
