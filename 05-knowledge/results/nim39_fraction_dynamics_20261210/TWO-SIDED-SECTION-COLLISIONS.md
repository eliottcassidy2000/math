# The exact two-sided cut overlap has a finite limit

Fix an odd positive integer $s$, an integer $z$, and the code $F(x)=Q((x-z)/s)$. Let $J_H$ be the normalized number of successful ordered raw XOR triples having a nondegenerate cut rectangle in **both** the raw and output addresses, with all possible cuts allowed. Normalize by $4^H$ as in the unrestricted count. For a canonical raw prefix $u<2^r$, write its affine section over the remaining bits as $Q(\lambda_u y+b_u)$, with $\lambda_u=3^{m_u}/s$. Let $U,V$ below be independent uniform canonical raw prefixes of width $r$.

**PROVED.** For all these sections
$$
 \lim_{H\to\infty}J_H=
       4+3\sum_{r=1}^\infty
        \Pr[U\ne V,\ (\lambda_U,b_U)=(\lambda_V,b_V)
                     \text{ as complete arithmetic states}].
$$
The nonnegative series converges exponentially in $r$. The number $4$ consists of $17/8$ from equal short matchings near the last bit and $15/8$ from the other possible matching. Only the latter can see the last two layers exclusively. The nonuniversal series accounts for two distinct raw prefixes with exactly equal arithmetic tails at a fixed cut. Thus the two-sided overlap contributes a bounded term to the unrestricted count, even though the earlier single-side upper estimates are powers of the width. [One-cut estimates](INTERLACED-PLANES.md) · [First-error cut transfers](INTERLACED-ONE-ERROR.md)

## The two matchings at a common cut

For a raw plane that is a rectangle, take its canonical cut $r$, the largest valuation of its three directions. Just below bit $r$, the two pairs of coincident low vertices have distinct words $u,v$. Their two upper words $Y,Z$ have opposite parity. The largest-valuation matching (within each of $u,v$) is identical on the output side because $F$ preserves all six pairwise valuations. Thus if the output is also a rectangle it has the **same canonical cut** $r$. With unrestricted upper bits, rectangles belonging to this cut have mass $3(1-2^{-r})$: at the first nondegenerate bit there are $3\cdot2^r(2^r-1)$ degenerate lower triples and four qualifying lifts, and each further bit preserves normalized rectangle mass. Conditional on this cut the two distinct lower prefixes are uniform, and the two upper words are uniform subject to opposite parity. This also follows by directly ordering the four corners of the rectangle.

Put $t=H-r$. The upper words of the two output columns must agree in order, or in reverse order. Removing $Q_t$ by bijectivity gives the alternatives:
* In the same matching, the two affine maps agree at $Y$ and at $Z$ modulo $2^t$. Since $Y-Z$ is odd, this is equivalent to equality of slopes and offsets modulo $2^t$.
* In the switched matching, $\lambda_uY+b_u=\lambda_vZ+b_v$ and $\lambda_uZ+b_u=\lambda_vY+b_v$ modulo $2^t$. Hence $\lambda_u+\lambda_v=0$ modulo $2^t$. When this holds, $Y+Z=(b_v-b_u)/\lambda_u$, an event of conditional probability $2^{1-t}$ for odd right-hand side and zero otherwise. At $t\ge3$ no two powers of three sum to zero modulo eight.

The two alternatives are disjoint because $Y,Z$ have opposite parity. Their exact cut contributions are therefore
$$
 3\Pr[U\ne V,(\lambda_U,b_U)=(\lambda_V,b_V)\bmod 2^t],
 \quad
 3\,2^{1-t}\Pr[\lambda_U+\lambda_V=0\bmod2^t,\ b_U-b_V\text{ odd}].
$$
The second is zero beyond $t=2$. The formulas use section histograms and apply at every width independently of the limiting argument.

## Both ends of the cut sum

For fixed $t$, as $r\to\infty$ the pair $(\lambda_U,b_U)\bmod2^t$ is asymptotically uniform on $(\langle3\rangle/s)\times\mathbb Z/2^t$. For $s=1,z=0$ this is the [canonical section law](SECTION-LIMIT.md). For the general case choose a uniform native address $v$ modulo $N=2^{r+t}$, then condition on the ordinary representative of $sv+z\bmod N$ being less than $2^r$. These are precisely the canonical affine-input prefixes evaluated through precision $r+t$. The native pair $(3^m,T^r(v))$ then yields the target section $(3^m/s,T^r(v))$ modulo $2^t$.

For completeness the conditioning preserves the quantitative mixing estimate $O_s(2^t/\sqrt r)$, which will also be used at growing $t$. Write the condition as a test $\phi$ on the real circle at the grid $v/N$. It is $2^t$ times the indicator of at most $s+1$ intervals, of total mean one before rounding at grid points. Approximate their endpoints on the coarser $2^{r+t-\lfloor r/2\rfloor}$-mesh. The error in the normalized integrals and grid averages is $O_s(2^{-r/2})$. Over the next $\lfloor r/2\rfloor$ expansions of the canonical tripling proof all iterates of the rounded step function are on allowed meshes. For the tripling transfer $L$, equally spaced preimages give $\|L^j\phi-\int\phi\|_\infty=O_s(2^t3^{-j})$ by counting each interval. The variation error in the $i$th expansion is thus $O_s(2^t(r-i)^{-1/2}(2/3)^i)$, exactly as in the canonical argument. Constant tests give independent binomial odd count and uniform endpoint on the full grid. The same elementary mixing of the binomial exponent modulo $\operatorname{ord}_{2^t}(3)$ gives the stated joint bound.

The fixed-$t$ limit of the same-matching contribution is $3/(2^t\operatorname{ord}_{2^t}(3))$. The orders are $1,2,2,4,8,\ldots$, hence summing gives $3(1/2+1/8+1/12)=17/8$. For $t=1,2$ the switched-matching limits are $3/2$ and $3/8$. At these two levels the error is $O_s(1/r)$: the indicated pair event has equal row and column averages for the uniform state law, so expanding the two laws about uniform kills the linear errors. For fixed $r$ and $t\to\infty$ only identical complete states at distinct prefixes survive in the same matching. It remains to exclude a contribution with both scales growing.

## Controlling the cuts between the two ends

Write $m=m_u$. If $w$ is the parity word of $u$, let $Y_w=B_w/2^r$ be the usual nonnegative Collatz branch offset divided by $2^r$. Set $L_u=s b_u$. The identities for the upper section give
$$
              L_u=3^m(u-z)/2^r+sY_w\in\mathbb Z .
$$
Here integrality follows from the branch formula or from the integral numerator for the iterate with odd denominator $s$. The uniform raw word yields independent fair parity bits. Consequently $m$ is binomial and $\sup_r\mathbb E\sqrt{Y_w}<\infty$ by the [fractional-moment recursion](EDIT-CLASS-SIZE.md). These are unconditional estimates, which suffice for a two-prefix collision.

Suppose $t>2+\log_2 r$ and $r$ is large. Put $l=\min(t,\lfloor r/8\rfloor)$, so equality of slopes modulo $2^l$ forces exact equality of counts: the order $2^{l-2}$ is greater than $r$. Condition on the first prefix and its count $m$, discarding the exponentially unlikely values outside $[0.4r,0.6r]$. For the second prefix $v$, the cost of $Y_w>2^{l/2}$ is $O(2^{-l/4})$. On the retained words, $L_v=L_u\bmod2^l$ permits only $O_{s,z}(1+3^m/2^l)$ integer values of $L_v$, since $|L_v|=O_{s,z}(3^m+2^{l/2})$. For each such value, $v$ lies in one real interval of length $s\,2^{r+l/2}/3^m$. Count the grid points in all of these intervals and divide by $2^r$. The result is
$$
   O_{s,z}\big((1+3^m/2^l)(2^{l/2}/3^m+2^{-r})\big)
                      = O_{s,z}(2^{-l/2}+e^{-c r})
$$
for an absolute $c>0$, since $l\le r/8$ and $0.6\log_2 3<1$. The probability bound including discarded words is $O_{s,z}(2^{-l/4}+e^{-c r})$. This controls the complete-state series exponentially by sending $t\to\infty$ at each $r$. Its sum over cuts with $r,t\ge B$ in this range is $O_{s,z}(e^{-c' B})$, splitting the bound at $t=r/8$.

For $t\le2+\log_2 r$, use $l=\min(t,\lfloor(\log_2 r)/5\rfloor)$ for large $r$. The state collision probability is at most $1/(2^l\operatorname{ord}_{2^l}(3))+O_s(4^l/r)$. Indeed, the squared norm of a probability vector is its uniform squared norm plus the squared distance from uniform, bounded here by four times the squared TV estimate. For $t\le(\log_2 r)/5$ the total error over these cuts is $o(1)$ as $H\to\infty$, since $r=H-O(\log H)$. The omitted uniform tail for $t\ge B$ is $O(4^{-B})$. For the remaining $O(\log H)$ cuts the bound is $O_s(H^{-2/5})$ each. Letting $H\to\infty$ and then $B\to\infty$ proves the two-end limit.

From this directory, `python3 -B two_sided_section_collisions.py 19 --denominator 9` computes both matching counts at a specified width and the partial permanent series up to $r=18$. Denominators 1 and 27 use the native and offset-14 sections. The complete arithmetic states are computed as $(3^m/s, T^r(i)-3^m\lfloor(si+z)/2^r\rfloor/s)$ on permuting the canonical native prefixes $i$. [Exact section counter](two_sided_section_collisions.py)

## Denominator nine wins the actual overlap at all sufficiently large widths

**PROVED with FINITE-EXACT partial sums.** The limiting overlap exceeds that of $(x-14)/27$ by at least $0.47169$ and at most $0.61745$ normalized units for $(x-2)/9$. Both exceed the corresponding native limit. The common four-unit boundary term cancels exactly, so every bit of this limiting difference comes from distinct prefixes with permanently identical arithmetic sections. These are actual successes of the unrestricted four-heap count. The result certifies their contribution even in a scenario where other configurations alter the global winner.

Here is an explicit tail bound for the permanent series. If $u\ne v$ in a complete collision at equal weight $m$, order the pair with $Y_u>Y_v$. Then $v-u=s2^r(Y_u-Y_v)/3^m>0$. At fixed $u$, the number of eligible $v$ is at most $s2^rY_u/3^m$, by counting integers in the half-open interval beyond $u$. Counting both orders bounds the unconditional pair probability by $2s\,\mathbb E[Y_w/3^m]$. If $w_i$ is parity bit $i$ and $M_{i+1}$ its inclusive prefix weight, then
$$
 \mathbb E[Y_w/3^m]=2^{-r}\sum_{i=0}^{r-1}2^i\mathbb E[w_i3^{-M_{i+1}}]
       =\tfrac16\,2^{-r}\sum_{i=0}^{r-1}(4/3)^i
       =\tfrac12((2/3)^r-2^{-r}).
$$
Thus the full weighted tail from $r=R$ onward is at most $9s(2/3)^R-6s\,2^{-R}$. This does not require an unquantified mixing constant. At $R=19$ the exact partial sums in the second column yield the following outward-rounded intervals for the limits and complete width-19 joint ordered counts.

| Section | Permanent sum through $r=18$ | Limit including boundary | Joint successful triples at $H=19$ |
|---|---:|---:|---:|
| Native | $13861738821/34359738368$ | $[4.40342,4.40748]$ | 1,211,595,058,656 |
| $(x-2)/9$ | $87224468685/34359738368$ | $[6.53856,6.57501]$ | 1,793,727,891,552 |
| $(x-14)/27$ | $33630656073/17179869184$ | $[5.95756,6.06687]$ | 1,630,228,981,344 |

The three exact width-eight joint counts are 282624, 354624 and 292704. The [independent ordered-plane replay](interlaced_one_error.py) checks both matching cells separately at every width through eight. The finite computations cover all prefixes at the stated widths. The eventual comparison uses the analytic tail bound for every remaining prefix width.

### Exactly which low-weight layers pay for the win?

**PROVED.** In the permanent sum, the entire one-odd and two-odd layers give

| Number of low odd steps | $(x-2)/9$ | $(x-14)/27$ | Difference |
|---:|---:|---:|---:|
| 1 | $43/72$ | $113/9216$ | $599/1024$ |
| 2 | $425/432$ | $42395/110592$ | $22135/36864$ |

The low layers together contribute an advantage of $43699/36864=1.185411\ldots$. The certified total interval above shows that **all higher weights combined favor denominator 27**, by between 0.5679 and 0.7138 units (outward rounded). Thus on this actual unweighted subcount the full advantage comes from cells of weight one and two, despite a strict reversal on their combined complement.

To evaluate the two rows, for positions $i_1<\cdots<i_m$ let $A=\sum_{l=1}^m3^{m-l}2^{i_l}$. At $m\le v_3(s)$ the canonical raw word is $u=z-(s/3^m)A\bmod2^r$. Its integer endpoint label at fixed $m$ is
$$
             L_u/3^m=\Big\lceil ((s/3^m)A-z)/2^r\Big\rceil .
$$
Two words coalesce precisely when these integer labels agree. If the bin occupancies are $n_b$, the summand at width $r$ is $3\sum_b n_b(n_b-1)/4^r$. For one odd bit and $r\ge7$ the sizes for the two sections are $(r-1,1)$ and $(1,r-4,1,1,1)$. For the first section all except the highest bit give the same bin. For the second section $i=0$ and the three highest bits each have a separate bin. For two odd bits and $r\ge9$, with $C=\binom r2$, the sizes are $(C-1,1)$ and $(C-r-2,r-1,2,1)$. For nine, only the two highest bits cross the top of the first bin. For 27 write $i<j$. All $j\le r-3$ fit in the first bin; at $j=r-2$ just the three largest $i$ move into the second. At $j=r-1$ the largest $i$ goes to the fourth bin, the next two to the third, and the others to the second. These inequalities include the offsets 2 and 14. For the few lower widths use the same explicit ceilings. To sum the tails, for a polynomial $P$ of degree $d$ use
$$
 \sum_{r\ge R}4^{-r}P(r)=4^{-R}\sum_{k=0}^{d}
           \frac{4^{-k}\Delta^kP(R)}{(1-1/4)^{k+1}},
 \qquad \Delta P(r)=P(r+1)-P(r).
$$
The weight-zero class has a single word at each width and contributes zero.
