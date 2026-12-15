# Every width sees a rank obstruction at a sufficiently sparse spectral edge

**CONDITIONAL on a zero-density inequality near the mod-four edge.** Write $\beta$ for the supremum of real parts of nontrivial zeros of $L(s,\chi_4)$. Assume $1/2<\beta<1$ and, for some fixed $1/2<\sigma<\beta$,
$$
 N_4(\sigma,T)=\#\{\rho:\Re\rho\ge\sigma,\ |\Im\rho|\le T\}
       \ll T^d,\qquad 0\le d<1-\beta .                            \tag{1}
$$
No zero at the supremum is required. In particular the implication below holds if $1-1/4400<\beta<1$, **even in the unattained case**, by an existing density estimate explained below. The actual value of $\beta$ is unknown.

For the odd primes $p_0=3,p_1=5,\ldots$ put $f_i=(p_i-1)/2\bmod2$, $b_i=(p_{i+1}-p_i)/2\bmod2$, and $z_i=(-1)^{f_i}$. For any $\delta>0$, integer $K\ge2$ and $\epsilon>0$ there is $c>0$ such that for **every** sufficiently large integer width $B$ with $B\le N^{1-\delta}$, at **every** alignment, among the complete blocks in $[0,N)$ there are $K$ with these simultaneous properties.

* The prime bits $f$ have pairwise Hamming distance at least $B^{\beta-\epsilon}$, even allowing complementation of individual blocks.
* The actual half-gap bits $b$ on their first $B-1$ sites have pairwise Hamming distance at least $B^c$.
* One needs at least $B^c$ pieces to turn any one of their sign words into any other by complementing whole pieces in place.

Thus the binary matrix of adjacent row XORs for **either** report at width $B$ has rank at least $\lceil\log_2 K\rceil$, even after fewer than the respective distance in total bit edits. Indeed all rows belong to a common translate of the span of their adjacent XORs. The half-gap conclusion also holds if the last bit of each block is included, since projection to the first $B-1$ bits cannot increase rank. These conclusions are uniform over widths and alignments. The [attained-edge theorem](GILBREATH-RANK-BANDS.md) requires no density saving but gives a positive proportion of widths per power band, and directly separates prime bits. Here the $K$ witnesses can sit further out, at polynomially spaced ranks.

## The scale distinction

Choose a small fixed $\eta>0$ and use the block width $B$ at prime **value** $X=B^{1+\eta}$. There is a sign block with total of magnitude at least
$$
                      B^{\beta-(1-\beta)\eta-o(1)}.                \tag{2}
$$
But **every subinterval** of every such block in $[X,2X]$ has total of magnitude at most
$$
                      B^{\beta-(1-\beta-d)\eta+o(1)}.              \tag{3}
$$
The gap in the two slopes is allowed. By (1) the slope in (3) is strictly negative.

To prove (3), note that every interval of $B$ ranks in this range has prime-value span $H\le B^{1+o(1)}$. For example take $H=B(\log X)^2$ and use the [short-interval input of the mismatch theorem](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line), with $\eta$ chosen so $1/(1+\eta)>7/12$. Here $H$ contains more than $B$ primes uniformly. For the sum with weights $\chi_4(m)\Lambda(m)$ on any such subinterval, a zero $\rho$ costs
$$
                O\left(X^{\Re\rho}
                \min\left(\frac{H}{X},\frac1{1+|\Im\rho|}\right)\right).
$$
This is the endpoint difference of $x^\rho/\rho$ from the [character explicit formula and unit-strip bound](GILBREATH-LOG-MISMATCH.md). To make summation literal, smooth the interval in log coordinates by a smooth probability density supported on $[-1/X,1/X]$, obtained by dilating a fixed bump. Only $O(1)$ integers at the endpoints can change, costing $O(\log X)$. The zero terms gain $O((1+|\Im\rho|/X)^{-2})$ by two integrations by parts, and trivial zeros contribute $O(1)$. The zeros with real part below $\sigma$ therefore cost $O(X^\sigma\log^2 X)$ by unit-strip counting. For the rest split at $T=X/H$ and sum dyadic tails using (1), giving
$$
                         O(X^\beta T^{d-1}).
$$
Prime powers beyond the primes cost at most $X^{1/2+o(1)}$ and partial summation removes the logarithmic weight with the same uniform bounds. Choose $\eta$ small enough that $(1+\eta)\sigma<\beta-(1-\beta-d)\eta$. This proves (3).

The oscillation of the prime-sign prefix sum across $[X,2X]$ is at least $X^{\beta-o(1)}$. This uses the compact filter in [§2 of the mismatch proof](GILBREATH-LOG-MISMATCH.md), applied with zero slope to a contained window. In detail, any power saving along a sequence of such intervals would give (1) of that proof with $m=0$ on a contained log window of width $(\log X)^{1-b}$ for $1<b<1/d$ (arbitrary fixed $b>1$ when $d=0$). A zero strictly closer to $\beta$ than that saving contradicts the filter estimate. The same deduction is given in [the automatic-direction argument](GILBREATH-AUTOMATIC-PATHS.md#unattained-edge-forbids-a-compact-nonconstant-profile). At any alignment remove the two partial blocks at the ends of an interval realizing this oscillation. Their cost by (3) is $O(X^{\beta-(1-d)\eta/(2+2\eta)})$ with a fixed power saving, since $(1+\eta)\beta-[\beta-(1-\beta-d)\eta]=(1-d)\eta$. At most $2X/B$ complete blocks remain. One has magnitude at least $X^{\beta-o(1)} B/(2X)$, proving (2).

## Separate the blocks and their orientations

Choose $\eta_1<\cdots<\eta_K$ in geometric progression of ratio strictly greater than $(1-\beta)/(1-\beta-d)$, with $\eta_K$ small enough for the preceding proof, $(1+\eta_K)(1-\delta)<1$ and $(1-\beta)\eta_K<\epsilon/2$. Then the $K$ disjoint prime-value ranges fit within the first $N$ ranks for all sufficiently large $B$. Use (2) to select one block in each range, and put
$$
       a_j=\beta-(1-\beta)\eta_j,\qquad e_j=\beta-(1-\beta-d)\eta_j .
$$
For $i<j$ we have $a_i>e_j$. The magnitudes of the two totals differ by at least $B^{a_i-o(1)}$. A change at one site can alter a total by only two, giving the first distance claim regardless of whole-block complementation.

On the signs $Z_i,Z_j$ of these two blocks, let $D$ count disagreements of the half-gap bits. Since $(-1)^{b_t}=z_tz_{t+1}$, the pointwise product $Z_i Z_j$ has exactly $D+1$ constant runs. On each of these pieces the first block agrees with the second up to a sign. Thus
$$
                  B^{a_i-o(1)}\le(D+1)B^{e_j+o(1)} .
$$
Any $0<c<\min_{i<j}(a_i-e_j)$ works. The same contradiction allows $E$ additional individual sign substitutions if $2E$ is added to the right side. This orientation test prices actual changes of an unknown sign, even though a single such change could alter all remaining signs. There is no assumption of a random sign model.

**Range near one.** Retune [the near-one density lemma (3)](GILBREATH-DEEP-MARKERS.md#a-density-estimate-close-to-one) **for conductor four alone**. For $0<b\le b_0=1/4400$ it gives
$$
           N_4(1-b,T)\ll (\log T)^8 T^{0.994b}.                     \tag{4}
$$
Here are the parameter changes. Set $\lambda=6b_0$, $U=T^{0.247}$ and $Y=T^{0.497}$. The fixed-character and principal-character bounds in the two contour shifts both use [Ford, Theorem 1](https://arxiv.org/pdf/1910.08209#page=1), with $m=4.45\lambda^{3/2}<0.00022409$. The character is nonprincipal in the detecting polynomial, so there is no zeta pole there. Its shifted integral has exponent at most
$$
                  m+0.247\lambda-0.497(\lambda-b_0)<-0.000003.
$$
The Gram-matrix shift has exponent at most
$$
                  m-0.247(\lambda-2b_0)<-0.0000004 .
$$
The factors from conductors are bounded since only $\chi_4$ and its square occur. As in the lemma the Gram pole contributes at most $O((\log T)^2Y^{2b})$ per row by summing inverse-square decay against the unit-strip zero count. For $R=N_4(1-b,T)$ the same inner-product inequality gives
$$
 R\ll (\log T)^6\big(Y^{2b}+R\,T^{-0.0000004}\big).
$$
Absorb the last term for large $T$ to obtain (4). If $1-b_0<\beta<1$, take $1-\beta<b<\min(b_0,(1-\beta)/0.994)$. Absorbing the log gives (1) with $\sigma=1-b$ and some $d<1-\beta$. The argument does not assume that a zero on the edge is known.

## One path, from any entrance depth

Take the actual larger-parent path to a first failure of height two at time $n$. At its last earlier wall one at $s$, it passes through the three and then pays the last unit at $s+1$. Fix a dyadic $B$ as above with $N=n$. In every full date block $qB,\ldots,qB+B-1$ with $q\ge1$, keep the [path record](GILBREATH-PATH-BLOCKS.md) consisting of the right endpoint modulo $B$ at the start and the $B+1$ deletion directions including the next step.

Let $U$ count blocks outside any chosen dictionary of $J$ such records. Draw an edge from block $q$ to residue $r$ for each odd payment at $qB+r$ in the dictionary blocks. Write $\nu$ for the maximum matching size. Then under (1), for each fixed $K$, all sufficiently large such widths satisfy
$$
             \lceil\log_2 K\rceil
             \ \le\ 3\big(1+U+J+(J+1)\nu\big).                    \tag{5}
$$
This follows by applying [the exact Lucas cut bound (4)](GILBREATH-PATH-BLOCKS.md#distinct-dates-and-residues-on-the-same-path) to the unedited prime bits. In particular a bounded dictionary with bounded exceptions forces unboundedly many **actual odd payments** on this one winner. The paid dates can be chosen in distinct residues and at pairwise distances at least $B$ by ordering the matched blocks and taking alternate ones. Dropping the single final toll still leaves unboundedly many. The bounds hold on the same widths for all choices of the earlier entrance depth below $B$. Thus for each fixed $0<\delta<1/2$, any entrance at most $n^{1-2\delta}$ can be ignored when testing the whole band $n^{1-2\delta}< B\le n^{1-\delta}$.

In the other direction, if the winner has bounded paid Nim weight (number of binary one-runs summed over positive payment dates), it has boundedly many paid dates. Then (3) of the same path argument forces unboundedly many distinct clean records at **every** such width. One need count only records containing an odd-height turn in a block without any odd payment. Repeating the same branch on many disjoint intervals cannot supply the missing rank. There is no numerical growth rate here since the threshold depends on $K$.

**OPEN.** An arbitrary clean path may have a large record dictionary, and many zero-sibling turns do not give integer loss. A general all-width conclusion also requires removing (1) or replacing the spectral argument. The strict inequality in (1) makes the exponent in (3) decrease with rank scale. A mean-square version with $d<2(1-\beta)$ alone would bound a typical block, whereas the signed race in (2) could be carried by rare exceptional blocks. Neither a blanket exclusion of the four-payment path nor Gilbreath follows.
