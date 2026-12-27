# The first growing stretch of the seven-cut comparison

**PROVED** for the original, unpermuted digit order, using the
[slot and fixed-prime estimates](chan-pak-prescribed-partner-density.md#3-fourier-estimate-with-an-exact-linear-restriction).
**FINITE-EXACT** failures of the all-primes version.
**OPEN** for all levels at sufficiently large prime and sevenfold-prime targets.
The distinction between the finite box and the asymptotic box in
[the previous test](chan-pak-centered-comparison-rank.md#a-finite-test-on-actual-right-words)
matters even at the same prime.

## 1. Pointwise theorem

Use exactly the [prescribed comparison](chan-pak-centered-comparison-rank.md#a-conditional-theorem-for-every-prescribed-prime).
Fix $0<\alpha<1/3$, $N=p$ or $7p$, $p$ prime. Put
$$
 U=N^\alpha,\qquad Y=N/U,\qquad
 k=\lfloor(1-3\alpha)\log_2 N/16\rfloor,\qquad D=2^k .
$$
Take **any one** eligible left port $(h,u)$, hence $h$ odd,
$\gcd(h,u)=1$, $U/2\le u\le U$, $0.8\le h/u\le0.9$.
Take every odd $v$ in $[V,201V/200]$ for $V=N/(2u+3h/4)$.
The canonical right word is the low-first complemented binary string
of $v-1$, with no padding. Require right content $G=1$, and
$b_0=(N-2uv)/h$ integral with $\gcd(b_0,v)=1$. The window gives
$0<b_0\le v$ and $h<2v$ eventually. Define
$$
 T=(b(v)-1)/2,\qquad T_0=(b_0-1)/2,\qquad e=T-T_0 .
$$
Keep $|e|\le Y/D$. At round $s\ge0$ set $M=D8^s$, retain $M\mid e$
and compare $i=\lfloor T/M\rfloor\bmod8$ to
$j=\lfloor T_0/M\rfloor\bmod8$. Write $K_{ij}$ for the counts,
$C_j=\sum_i K_{ij}$ and $W_s=\sum_j C_j$.

For each fixed $\epsilon>0$ the following hold **uniformly** over
the two lanes, the left port and every $s$ satisfying
$$
            \log_2(8M)\le(7/2-\epsilon)k .
                                                               \tag{1}
$$
With $\rho=\prod_{\ell>2,\ \ell\ {\rm prime}}(1-\ell^{-(\ell-1)/2})$
and $\gamma_p=1$, $\gamma_{7p}=6/7$, one has
$$
 \begin{aligned}
 W_s &=(1+o(1))\,4\log(201/200)\,\rho\gamma_N
                                \frac{Y}{hDM},\\
 K_{ij}&=C_j/8+o(W_s)\qquad(0\le i,j<8).
 \end{aligned}                                                 \tag{2}
$$
Here $\log$ without subscript is natural. In particular $W_{s+1}/W_s
=1/8+o(1)$. Every balanced cut has signed sum $o(W_s)$, so
$$
               252 Q_s=o(W_s^2)
$$
for the actual seven projective cuts. Uniformity allows summation
over **any** nonempty sublibrary of left ports before forming $Q_s$.
We need no uniformity of the requested digit $j$.

This proves the requested bound for any initial number of octal
rounds below $(5/6-o(1))k$ in the sense of any fixed smaller
coefficient. It does not reach the last rounds. At $\alpha=1/4$
the guaranteed prefix has any rate below $5/384$ times $\log_2 N$,
whereas reaching zero by divisibility would take about
$(23/96)\log_2 N$ rounds.

## 2. A dyadic Fourier estimate with four long runs and two short ones

The difficulty is the **sum** over all dyadic characters. The earlier
[three separated run pairs](chan-pak-prescribed-partner-density.md#large-dyadic-levels)
give frequency-by-frequency decay. Here two full pairs pay for the
frequency count. A short middle pair gives a power saving **on
average over the same frequencies**. We can leave interactions
between consecutive pairs in place.

Freeze the top and bottom $k+O(\log\log N)$ bits of a word of length
$n=\log_2 Y+O(1)$. The precise freezing in §4 leaves a contiguous
fair middle. Impose $v\equiv v_*\bmod q$ for $q=7h$. In estimates
normalize by multiplying the indicator of this event by $q$.
After two endpoint runs of length $\lceil\log_2 q\rceil$ there
remain at least
$$
       (1-3\alpha)\log_2 N-2k-O(\log\log N)
                    \ \ge\ 14k-O(\log\log N)
$$
bits. Consider a character of $T$ of exact conductor $2^a$,
$1\le a\le\log_2(8M)$, with odd numerator $c$. Allow arbitrary
additional linear phases in the free bits, even depending on $c$,
and a character of a fixed finite list of odd slot profiles, or
the first two rows at one growing odd prime $\ell\le n+1$.

For large $a$, take $r=\lfloor\lambda a\rfloor$ for fixed small
$\lambda>0$ with $2\lambda<1$ and
$(4+2\lambda)(7/2-\epsilon)<14$. Between the endpoints retain
the runs in the table, low bit first, with one frozen site between
each consecutive pair of runs, including the endpoints.

| run | left endpoint | $X_1$ | $Y_1$ | $X_2$ | $Y_2$ | $X_3$ | $Y_3$ | right endpoint |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| length | $\lceil\log_2 q\rceil$ | $a$ | $a$ | $r$ | $r$ | $a$ | $a$ | $\lceil\log_2 q\rceil$ |

Freeze any unused bits. By the [one-apex slot formula](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places)
the interactions of an odd profile across different runs factor
through finitely many linear sums of the bits, using powers of the
nonzero bases $1\pm1/z$ and their inverses for slot $z$.
Zero bases contribute only at distance one. Fourier expand the
phase of these cross terms on the finite space of the sums. Its
Fourier absolute sum is $O(1)$ for a fixed list and $O(\ell^C)$
for two moving rows because the number of runs and rows in the
latter case is bounded. This leaves arbitrary within-run phases
and linear terms. The bound below applies separately to each term.

Use $L^2$ with uniform probability on each run. Put the left endpoint
and all $X$ runs on the row side, the other runs on the column side.
The mixed coefficient of $T$ at distance $d$ is
$-2^{\max(0,d-2)}$. Hence the endpoints have **no** dyadic cross
terms with the opposite side. Inside the six runs, a cross term
$X_i,Y_j$ with $i<j$ vanishes since the intervening runs include
at least $a$ sites. For $i=j$ the phase is exactly
$\exp(-2\pi\mathrm i c x_i y_i/2^a)$, reading the $X_i$ bits
in reverse significance and $Y_i$ forward. The terms with $i>j$
are allowed to be arbitrary unit phases on those pairs.

First handle the progression. Group rows according to their
contribution to $v\bmod q$ and columns by the complementary
contribution. For each fixed interior row vector an endpoint
contribution has maximum mass $\le 2/q$ since its bit weight
is a unit modulo $q$ and it runs over at least $q$ consecutive
integers up to translation and dilation. The same holds for
columns. In each of the $q$ groups, sum out the endpoints,
retaining their possibly oscillating within-side weights. The two
resulting functions of the interior vectors have $L^2$ norms at
most $2/q$ each. Thus the normalized estimate costs at most
$q\cdot q\cdot(2/q)^2=4$ times the interior operator norm.
This avoids two full-length gaps at the ends.

The triangular interior kernel has norm at most the product of
the three individual diagonal norms. To see this, transform
$y_3$ to $x_3$ first. Multiply by the phases from $x_3$ to the
still present $y_1,y_2$, then transform $y_2$ to $x_2$, multiply
by the $x_2,y_1$ phase, and finish with $y_1$ to $x_1$.
The intervening multiplications are isometries. The two full
transforms each have norm $2^{-a/2}$ by orthogonality.

For the middle transform $B_c$, put $H=2^r$. Its fourth power of
operator norm is at most $\operatorname{tr}((B_c B_c^*)^2)$.
Averaging the latter over **all** $c\bmod2^a$ gives
$$
 \Pr_{x,x',y,y'<H}\{2^a\mid(x-x')(y-y')\}=2/H-1/H^2 .
$$
The product has magnitude below $2^a$. Restriction to odd $c$
costs at most a factor two in this nonnegative fourth moment.
Consequently the mean middle norm for odd $c$ is $O(2^{-r/4})$.
The sum over all $2^{a-1}$ odd numerators, with the two full
norms included, is therefore
$$
                  O(2^{-r/4})                                  \tag{3}
$$
times the odd-profile cost. In particular it is summable in $a$,
even with arbitrary frequency-dependent linear twists.

## 3. Recovering the actual comparisons

At fixed bounded $a$ or at zero frequency use the
[bounded-level argument](chan-pak-prescribed-partner-density.md#bounded-levels-and-fixed-primes).
For clarity, with a fixed list of primes and a fixed conductor
cutoff, leave gaps larger than the cutoff in bits between the
two endpoints and the center. After the odd cross-term expansion,
the normalized progression costs at most four as above. On the
long central interval any nonzero odd character contracts by the
periodic switches with an interior free bit. They keep all other
active switch interactions zero by the common period and by
spacing beyond the dyadic range. Their mixed difference is nonzero
at some active prime by the slot rank test. Linear twists change
the intercept and leave the contraction intact. With just a
nonzero bounded dyadic frequency repeat sufficiently separated
full pairs. Thus every bounded nontrivial frequency here tends
to zero. Sum (3) beyond the cutoff and then send the cutoff to
infinity.

For a single growing prime $\ell$, use a cutoff
$S=\lceil A\log_2\ell\rceil$ with $A$ large enough that the sum
of (3) beyond it, even after the polynomial profile cost, is
$O(\ell^{-4})$. At $a\le S$ for a nonzero odd character, the
[two-row estimate](chan-pak-prescribed-partner-density.md#moving-odd-primes)
applies unchanged. Separate endpoints from the center by $S+2$
sites and enlarge each test-pivot spacer to $S+2$. There are still
$\gg_A k/\log\ell$ groups. All dyadic test-pivot interactions
vanish, and pure test terms cancel upon differencing. The odd
filter gives exponential decay in $k$ before polynomial factors
in $\ell\le n+1$. This proves the same moving-prime tail as in
the cited proof. In these statements the zero frequency with no
odd character is evaluated by interval counting for $v\bmod q$.

On the progression where $b_0$ is integral,
$$
                  T_0\equiv h^{-1}((N-h)/2-uv)\pmod{8M}.
$$
Thus a frequency on $T_0$ adds only a linear phase. Inverting
$M\mid T-T_0$ at each fixed list of odd places shows that
the probability of the progression, divisibility, and $G=1$
is $(\rho+o(1))/(qM)$ on each free cylinder. Indeed the zero
character contributes the uniform model. Conditional on progression
and divisibility, the chance of $\ell\mid G$ at a sufficiently
large moving prime is at most
$\ell^{-2}+O(\ell^{-4}+e^{-c' k})$ from testing the first two rows.
The singleton cover excludes primes greater than $n+1$.
This justifies taking the full product by truncation.

For the digit cell $i,j$, the allowed pairs of residues modulo
$8M$ are $(iM+d,jM+d)$ for $0\le d<M$. The Fourier coefficient
at $(a',b')$ is zero unless $a'+b'=0\bmod M$, and otherwise is
$$
           (64M)^{-1}\exp(-2\pi\mathrm i(a'i+b'j)/8).
$$
Subtract the average over $i$ at the same $j$. All terms with
$8\mid a'$ vanish, in particular the zero frequency on $T$.
For each $a'$ at most eight $b'$ remain. The sum estimate (3)
therefore gives $o(1/(qM))$ for the difference in probabilities
with every fixed content truncation. The omitted content tail
costs arbitrarily little on the same scale by the preceding
bound without digit restrictions. This proves the column estimate
on each cylinder without assuming any distribution for $j$.

## 4. From cylinders to the full real window

Write $w$ for the complemented bits and $\theta=\sum_i w_i2^{-i-1}$.
Use $b=v\theta+O(n)$ from the
[binary slope identity](chan-pak-prescribed-partner-density.md#2-working-backwards).
On the plane $(v/Y,\theta)$ the admissible region, up to
$O(n/Y)$ perturbations of its sloping boundaries, is
$$
 V\le v\le201V/200,\qquad
 \left|\theta-\left(\frac{N}{hv}-\frac{2u}{h}\right)\right|
                          \le \frac{2Y}{Dv}.
$$
For large $N$ this lies strictly inside $1/2<\theta<1$, so the
oddness and first contact are automatic. Its area is
$4\log(201/200)/D$. All boundaries have uniformly bounded length.
Split first at powers of two for $v-1$, fixing $n$. Fix
$k+\lceil2\log_2 n\rceil$ high and as many low bits. This gives
dyadic rectangles of mesh $O(1/(Dn^2))$ with free contiguous
middles. Before imposing tests each rectangle contains exactly
$Y$ times its area in words, using aligned half-open intervals for
$v-1$ and the binary fraction. The top bit is fixed to give length
$n$. Boundary rectangles, including the slope error and the
translation by one, have total area $o(1/D)$. On these use the
upper bound $O(1/(qM))$ per word from §3 without real restrictions.
Thus even after the arithmetic tests their total contribution is
negligible.

Finally $v\equiv N/(2u)\bmod h$ has seven lifts modulo $q=7h$.
Any common prime of $b_0,v$ divides $N$, and $v<p$ eventually.
All lifts work in the prime lane. In the sevenfold lane one
fails, since if $7\nmid h$ one must avoid $7\mid v$, while if
$7\mid h$ one must avoid $7\mid b_0$ and $b_0$ changes by $-2u$
per lift step. Summing §3 over the allowed lifts and rectangles
gives (2).

## 5. What the 39 chart remembers

Use the [dyadic packing of 39](chan-pak-thirty-nine-dyadic-packing.md#where-the-15-and-24-go).
Its 15 base choices are the nodes of the three-bit prefix tree.
The level of valuation $v$ has $2^{3-v}$ nodes. Each internal
node has an extra choice for every descendant leaf, precisely
the double packings in the chart. Thus there are 24 marked
ancestor-leaf incidences and
$$
                   8(1)+4(3)+2(5)+1(9)=15+24=39.
$$
This is useful for the seven cuts because each incidence can
carry the sign of the next bit of its leaf.

Normalize signs to be positive at infinity, labeled 7. The
three-bit labels
$\phi=(7,6,4,1,2,5,3,0)$ identify the seven projective signs with
the nonconstant Walsh characters. This follows by listing the
seven translates of $\{\infty,1,2,4\}$ modulo seven, keeping
infinity fixed. The normalization matters as in
[MISTAKE-642](../01-canon/MISTAKES.md).
Give the leaf $x$ mass
$\mu(x)=\sum_{\phi(i)\oplus\phi(j)=x}K_{ij}$. Read low bits first.
For a prefix $a$ of length $r<3$, let $d_r(a)$ be the mass of
its zero child minus the mass of its one child. Then the $2^r$
signed sums whose highest frequency bit is $r$ are exactly
$$
                H_{2^r} d_r,\qquad r=0,1,2 ,
$$
where $H$ is the unnormalized Walsh matrix. This follows by
factoring each character at its highest bit. Consequently
$$
 Q_s=\sum_{r=0}^2\|(H_{2^r}d_r)_-\|_2^2,\qquad
 W_{s+1}=\mu(0)=\frac{W_s+d_0(0)+2d_1(0)+4d_2(0)}8 .
$$
Here $x_-=\max(0,-x)$ coordinatewise. The second formula shows
exactly which four off-branch differences are charged by the
seven-cut test but unnecessary for the count. For example a
weaker sufficient criterion for the same $5/48$ retention is
$$
          d_0(0)_-+2d_1(0)_-+4d_2(0)_-\le W_s/6 .
$$
It follows from the seven-cut criterion by summing within each
frequency group and applying Cauchy–Schwarz. The chart keeps
only the syndrome, so it cannot reconstruct the two original
digits or their arithmetic carries.

For a second reading of the same table, the
[ordered valuations at start two](zeckendorf-walsh-39.md#4-an-ordered-reading-at-consecutive-integers)
and four line families recover its symmetric part over the rationals.
All seven comparisons are then determined. The nine undetected directions
are skew and disappear from every quadratic sign comparison. The
[projective frame calculation](zeckendorf-knight-frames.md#4-the-two-and-three-independent-constraints)
describes the separate integral obstruction for signed knight moves.
Neither reconstruction bounds the observed signs on actual words.

The three-bit Rule 90 boundary is
$P(x,y,z)=(x,x\oplus y,x\oplus z)$ in low-first order.
On syndromes it simply permutes frequencies by $P^\top$ and
preserves $Q_s$. Applied instead to the original digit names,
it need not preserve $Q_s$ because $\phi$ is nonlinear.
For example take three copies of $(0,i)$ for $1\le i\le7$,
four of $(0,0)$ and one each of $(0,1),(2,5)$. The raw permutation
takes $Q_s$ from 4 to 2 at unchanged $W_s=27$, trace 4.
This crosses the proposed threshold. The example is a formal
control on the choice of coordinates.

## 6. The original narrow test can fail on a prime and on its multiple

**FINITE-EXACT.** Use all distinct left ports in §1, with strong
content-one inputs. The entries below are $(W_s,W_{s+1},Q_s)$
in order, stopping when there are only exact hits or no survivors.
These four tests have $D=1$ and $b_0,v$ primitive as required.

| $N$ | $\alpha$ | Actual stages | Exact hits |
|---:|---:|---|---:|
| 1,000,003 | $1/4$ | $(8,0,96)$ | 0 |
| $7\cdot1,000,003$ | $1/4$ | $(47,6,171),(6,0,28)$ | 0 |
| 5,024,177 | $1/4$ | $(37,6,44),(6,2,0),(2,2,0),(2,1,0)$ | 1 |
| $7\cdot29,999,989$ | $1/5$ | $(1389,173,1700),(173,26,75),(26,2,156),(2,0,8)$ | 0 |

Thus at 1,000,003 even the first step loses every word, although
the [wider three-digit box](chan-pak-centered-comparison-rank.md#a-finite-test-on-actual-right-words)
gave 36 exact hits. At 209,999,923 two successive passes precede
a failure. Neither fact contradicts the sufficiently-large
hypothesis. At 5,024,177 the seven-cut inequality fails in the
first round but the three zero-branch differences are $(-3,3,2)$,
so the weaker bound in §5 succeeds there and in every later round.
The surviving pair is $(29,35),(41003,54787)$.

**Completeness.** The choices of $U$ imply $h<47$. For order eight
the 6,008 strong types have minimum height 45 by direct enumeration.
Every strong tournament of order $n>8$ has a strong induced
subtournament of order $n-1$. Indeed take a longest nonspanning
directed cycle. If its length is below $n-1$, every outside vertex
either beats or loses to the entire cycle by the insertion test.
Strength forces both kinds and an arc from the losing to the
winning kind. Inserting both into one edge extends the cycle by
two, and if that would span, replacing one vertex by the two
gives length $n-1$. Every path in a deletion lifts by inserting
the deleted vertex, so the height cannot decrease. Heights are
odd and at 45 the prime three divides $G$ by the
[slot test](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).
Thus only orders through seven can contribute. The code computes
$G$ there by nonempty path covers, takes all roots, and obtains 28
primitive slope ports before the size restriction. On the right
it compares enumeration of the whole interval with progression
enumeration and uses all relevant prime profiles for $G$.
No stronger two-slot filter is substituted.

**Reproduction.** With nauty's gentourng, run the
[checker](../04-computation/experiments/chan_pak_seven_cut_prefix.py).

    python3 -B 04-computation/experiments/chan_pak_seven_cut_prefix.py

The checker also verifies the normalized projective signs, the
39-chart transform and Rule 90 control, and small short-run moments.
SHA-256 of the source is
`10272a5c9f201db258ebb2b7b5127f9600ea5913c91032601668d3c4b82e6b24`
and of standard output is
`ee0cd0ab813d5978204aa855d594cc95ebe822eb1787ca792d2f92bdaeb30c5b`.
