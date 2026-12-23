# A prescribed partner keeps the full prime-support law

**PROVED.** We can impose the target's exact linear Diophantine equation,
realize three of its four coordinates, and preserve the universal-content
density while forcing growing binary precision on the fourth. The remaining
integer discrepancy is explicit. This is a partial result on
[Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Use the [rooted matching identity](chan-pak-prime-port-matching.md#a-port-and-a-scale).
A port $(h,u)$ records the Hamilton count and the count of ordered two-path
splits with the first possibly empty and the second starting at a named
root. Two realized ports $(h,u),(b,v)$ give an actual count
$$
                           H=hb+2uv .
$$
The construction adds a sink to the first tournament, takes the converse
of the second, and reverses only the root edge across their ordered join.
The second case in the count consists of paths using that reversed edge.
For strong input tournaments the result is strong, since both sides can
reach the return edge and the added sink reaches the right side.

## 1. Target-dependent theorem

Fix $0<\alpha<1/3$. Let $N=p$ or $7p$ with $p$ a sufficiently large prime.
Choose **any** realized left port with
$$
            \gcd(h,u)=1,\qquad u/2\le h\le u\le N^\alpha .
$$
Set $k=\lfloor(1-3\alpha)\log_2 N/16\rfloor$, $D=2^k$.
For either prescribed sign there is a family of
$\gg N/(uhD^3)$ distinct right coordinates $v$ with

* a primitive **formal** port $(b_0,v)$, $0<b_0\le v$ and $hb_0+2uv=N$,
* an actual strong one-apex port $(b,v)$, with $b-b_0=2D j$ and
  $0<|j|\ll N/(uD^2)$ of that sign.

On the uniform family constructed below the set of primes dividing
$G$ of the right tournament converges in total variation to the same
independent law as in the [unconditioned theorem](chan-pak-universal-content-density.md).
In particular the proportion with $G=1$ tends to
$$
 \rho=\prod_{\ell>2\ {\rm prime}}(1-\ell^{-(\ell-1)/2})
      =0.63813001617756565597\ldots .
$$
All estimates are uniform in the displayed choice of left port.
One can instead let the real window meet zero, by centering the desired slope
in its prefix cell, keeping the same size and density estimates
and dropping the strict sign requirement.

Here $G=\gcd_i (i-1)!f_i$ with $f_i$ counting ordered nonempty
$i$-path covers. It is a property of the **right input**. The reversed
edge breaks homogeneity, so the [intact-block obstruction](chan-pak-intact-block-quotient.md)
does not apply to this join. No coprimality of the actual $(b,v)$ is
assumed. The actual discrepancy is
$$
                        H-N=2hD j .
$$
Even with a majority of good inputs, positive and negative indices need
not include zero. The count is of distinct $v$, with possible repeated
heights. The [three-tenths window](chan-pak-two-root-window.md) has
smaller absolute error for fixed moduli and different constraints.

An explicit left family uses the word $10^r$ in the convention below.
It gives $(2^r+1,2^{r+1}-1)$, primitive for even $r$. When $r\ge2$
is a power of two every odd prime divisor of $2^r+1$ is at least
$2r+1$ by the order of two. But every prime divisor of $G$ is at most
$r+2$ by the singleton cover. Thus both inputs can have $G=1$ with
growing left size. The smallest example is $(5,7)$.

## 2. Working backwards

For a binary word $w$ of length $n$, add an apex beating the marked
sites of an increasing chain and take the converse rooted at the apex.
The [ordinal selector](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md)
on singletons, or a split at the apex, gives
$$
 v=1+\sum_{i=0}^{n-1}(1-w_i)2^i,\qquad
 b=1+\sum_{i<j} w_i(1-w_j)(2^{j-i-1}+[j=i+1]).
$$
Indeed in the original direction count splits ending the first path at
the apex. If its predecessor is $i$, every earlier site can be placed
on either path and later ones must go on the second. Put
$W=\sum_i w_i2^{-i-1}$. Expanding $(v-1)W$ and summing the reverse
geometric tails gives $b=vW+O(n)$, uniformly. Converse preserves all
cover counts by reversing the paths.

Set $Y=N/(2u+3h/4)$. Restrict $v$ to
$[Y,Y+Y/(100D)]$. Choose a full aligned binary cylinder for $v-1$
of length $\asymp Y/D$ inside this window, avoiding the single possible
power-of-two boundary. This is possible by taking the longer part and
then an aligned dyadic subinterval of at least one quarter its length.
It fixes the top $k+O(1)$ bits and gives $n=\log_2 Y+O(1)$, $w_{n-1}=0$.
The desired slope $b_0/v=N/(hv)-2u/h$ differs from $3/4$ by at most
$1/(20D)$. Set the first $k$ letters of $w$ to the digits of the
dyadic cell with lower endpoint $3/4+1/D$ or $3/4-2/D$.
These fix the low bits of $v-1$ and give $w_0=1$. Since $n/v=o(1/D)$,
these choices determine the sign and give $|b-b_0|\ll v/D$.
For a real slope interval meeting zero discrepancy, take the prefix
cell beginning at $3/4$ and center the target inside it, replacing
$3/4$ in $Y$ by $3/4+1/(2D)$. This statement about the interval
leaves open which integers occur.

First require $v\equiv N/(2u)\bmod h$. Choose one lift $v_*\bmod q$
with $q=7h$ for which $(b_0,v)$ is primitive. Any common prime divides $N$.
For $N=p$ we have $v<p$. When $N=7p$ and $p\mid v$ we also have
$p\mid b_0$ because $p\nmid h$. Then $h(b_0/p)+2u(v/p)=7$. This is impossible for
$u\ge4$ and can be excluded by removing at most three individual
values of $v$ for smaller $u$. At 7 choose $v$ nonzero modulo seven if
$7\nmid h$. Otherwise $v$ is zero modulo seven and $b_0$ changes by
$-2u$ when $v$ increases by $h$, so avoid its one forbidden class.
For $N=p$ there is no small prime to remove.
Finally require
$$
    h T + uv \equiv (N-h)/2\pmod D,\qquad T=(b-1)/2 .           \tag{1}
$$
As $h$ is odd this gives precisely $b\equiv b_0\bmod 2D$ on our
progression. Only a contiguous middle of $n-2k+O(1)$ fair bits
remains. We prove that the two tests have joint probability
$(1+o(1))/(qD)$ and retain the full prime-support law. The bounded
deletions above do not affect the result.

## 3. Fourier estimate with an exact linear restriction

Use the [slot formula and fixed-prime rank calculation](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places).
At an odd prime $\ell$ the profile is $P(z)/z^{n+1}$ for
$1\le z\le d_\ell=(\ell-1)/2$. Its vanishing is equivalent to
$\ell\mid G$. We test either all coordinates at a fixed finite list
of primes or the first two at one growing $\ell\le n+1$.
Write $e_m(x)=\exp(2\pi i x/m)$.

Fourier invert the progression and (1). For the zero odd character
and zero dyadic frequency, the progression alone has probability
$1/q+O(2^{-n+2k})$ by the contiguous middle and odd $q$. For all
other characters we bound sums of absolute values **before** the
normalizing $1/(qD)$. The dyadic conductor is $2^s$, $0\le s\le k$.
There are at most $2^s$ dyadic frequencies at level $s$. The
coefficient on $T$ at positive level is odd modulo $2^s$.

Divide the middle into two end intervals of length
$\lceil\log_2 q\rceil$ and a central interval of length $L$, separated
by two frozen gaps of $k+2$ sites. Uniformly,
$$
 L\ge (1-3\alpha)\log_2 N-4k-O(1)\ge 11k
$$
eventually. The coefficient of a pair at distance $d$ in $T$ is
$-2^{\max(0,d-2)}$. Thus there are no cross terms at the dyadic place.
For the odd phases every cross term across separated intervals factors
through linear sums of the bits weighted by $r^{\pm i}$, by the slot
formula with $r=1\pm1/z$. Zero bases make no contribution at these
distances. Expand the function of these finitely many sums into linear
characters. Its Fourier absolute sum is bounded by the size of the
summary space, a constant for a fixed list and at most $\ell^{C_0}$
for two rows at a moving prime. This leaves three separate averages
with arbitrary extra linear phases.

Sum over the progression frequency using the two end intervals.
Each end average, as a function of that frequency, has squared
$\ell^2$ norm at most 2 with counting measure. Indeed its unweighted
distribution of $v\bmod q$ has maximum atom at most $2/q$ by binary
enumeration, and weighting by unit phases can only decrease the
absolute mass in each residue. Apply Parseval, then Cauchy–Schwarz
between ends. It therefore costs a factor at most 2 to sum **all**
progression frequencies, times the uniform bound for the center.
This saves the growing factor $q$.

### Large dyadic levels

In the center keep three groups. Each has two runs of $s$ fair bits
separated by one site, with $s+2$ spacer sites between groups.
The total length $8s+7$ fits for large $k$. Freeze everything else.
Expand odd cross interactions as above, now for six runs. There is
still a fixed or polynomial cost. Between the two runs of each
group the cross term of $T$ is exactly $-xy$, reading the left
run in reverse binary significance and the right run low bit first.
The other terms are separate. For odd $a$,
$$
 \left|\mathbb E_{x,y\bmod 2^s} f(x)g(y)e_{2^s}(axy)\right|
 \le 2^{-s/2}\qquad (|f|,|g|\le1)
$$
by Cauchy–Schwarz and orthogonality. Thus the total cost summed over
levels $s>S$ is $O(2^{-S/2})$ for fixed profiles or
$O(\ell^{C_1}2^{-S/2})$ for two moving rows, counting the dyadic
frequencies already. All powers $C_i$ here are absolute in the
two-row case.

### Bounded levels and fixed primes

For a fixed list take $S$ fixed first. A bounded positive dyadic
level with no odd profile contracts exponentially by using a linear
number of separated run pairs in the last argument. For a nontrivial
odd character use many disjoint switches with endpoint gap $a$ a
large common multiple of the $\ell-1$, larger than $2S+2\max\ell+6$.
Leave endpoints and one interior site $j$ free in each window,
and separate windows by more than $S+2$. Reveal whether the endpoints
differ. When they do, switching their order gives a fair bit.
Its only interaction with other free sites is with its own interior
bit. Exterior odd interactions cancel by the periods and the
dyadic ones vanish by distance.

Some choice of $j$ has nonzero mixed coefficient at one active odd
prime. Indeed for a character with row weights $a_1,\dots,a_d$ there
the offset response minus the bare response is
$$
  \sum_{t=1}^d(a_t-a_{t+1})\psi_t(j)-a_1[j=1],
  \qquad a_{d+1}=0,\quad
  \psi_t(j)=\frac{r_t^{-j}-r_t^j}{t(t+1)},\quad r_t=(t+1)/t .
$$
Here $\psi_d=0$. Testing $j=2,\ldots,\ell$ spans every residue of
$j\bmod\ell-1$, so vanishing would force all $a_t$ equal by the
Vandermonde argument in the slot proof. Then $j=1$ forces $a_1=0$.
A nonzero odd component cannot be canceled by other primes or by the
dyadic character. Conditional on the interiors, average the switch
bits first. For each active window the average of the two possible
absolute cosines over its interior is bounded strictly below one
uniformly in any linear twist, by compactness and the nonzero phase
difference. The interiors and activation events are independent.
This gives exponential decay at every bounded level. Now send $S$
to infinity in the large-level estimate. Fourier inversion gives
the desired two-test probability and joint uniformity at every
fixed finite list.

### Moving odd primes

For two rows and nonzero odd frequency take
$S=\lceil A\log_2\ell\rceil$ with $A$ large enough to reduce the
large-level bound to $O(\ell^{-4})$. For $s\le S$ apply the
[two-slot estimate](chan-pak-universal-content-density.md#two-slots-suffice-for-the-moving-tail)
in the central interval. In each group increase the two test-to-pivot
spacers to $S+2$. Then every dyadic test-pivot interaction vanishes,
including across groups. Pure test phases cancel in Cauchy–Schwarz
and arbitrary linear terms do not affect the bound. The odd filter,
jump atom and carry estimates are unchanged. The group lengths remain
$O_A(\log\ell)$, so this costs $O_A(e^{-c_A L})$ before the polynomial
factors. As $\ell\le n+1$ and $L$ grows linearly in $n$, all polynomial
costs are absorbed. Uniformly for sufficiently large $\ell\le n+1$
we obtain, conditional on the two tests,
$$
         \Pr(\ell\mid G)\ \le\ \ell^{-2}
                    +O(\ell^{-4}+e^{-c' L}).
$$
The zero odd character contributes exactly the main upper bound
$\ell^{-2}$ after conditioning on the tests. The other characters
are averaged with the $\ell^{-2}$ normalization. Summing the tail
and using $G\mid n!(n+1)!$ proves total variation convergence as in
the unconditioned proof. Deleting a bounded number of exceptional
words changes the whole law by $o(1)$.

## 4. A necessary amount of variation in the real slope

**PROVED.** Suppose the left inputs too are one-apex words in this
convention, or more generally that there are $O(1)$ values of $h$ per
$u$ in a target-independent library. Let $\delta=(1-3\alpha)/16$.
For every $\epsilon>0$, for almost every prime $p$, **simultaneously**
for $N=p,7p$, every match in these windows satisfies
$
                       |j|>N^{\delta-\epsilon}.
$
This includes the real slope window meeting zero. Even the union of
$O(N^\beta)$ prescribed centers in $[0.6,0.9]$ per left port has the
same conclusion with exponent $\delta-\beta-\epsilon$ for $\beta<\delta$,
provided the list is fixed over each dyadic range of primes.
The real and binary estimates above are uniform in such a center
by moving the prefix cell to the neighboring dyadic grid.

Indeed on $X\le p<2X$ we have $D\asymp X^\delta$ with a bounded
number of possible values. Once $u$ is fixed, a binary left input
is determined up to trailing ones, which change neither coordinate.
Each eligible $v\ll X/u$ has $W$ in a union of intervals of length
$O(X^{-\delta})$ around the centers. Each such interval fixes the
low $k$ bits of $v-1$ up to boundedly many choices, by digit reversal.
Hence there are $O(X^\beta(X^{1-\delta}/u+1))$ choices. Summing over
$u\ll X^\alpha$ gives $O(X^{1-\delta+\beta}\log X)$ possible port
pairs. Each pair, value of $D$ and integer $j$ specify one value of
$N=hb+2uv-2hDj$. The number of primes covered with
$|j|\le X^{\delta-\beta-\epsilon}$ is $o(X/\log X)$, also when the
exponent is negative and only zero is tested. Adjusting constants
and summing dyadic intervals proves the claim by the elementary
prime counting lower bound.

This is why the positive density theorem cannot by itself give
Chan–Pak. A target-independent list of too few slopes removes the very
answers required for the last step. Allowing the full range of slopes
or many first counts for the same second coordinate evades this bound.

### The information an exact lift must retain

**PROVED.** There is an entropy version with arbitrary left ports and
joint finite-place observations. Choose any distribution on targets $N$
in a fixed lane at scale $X$ and select a witness for each one, allowing
randomization. Assume $u\ll X^\alpha$, $v\ll X/u$ and a canonical
binary right input. Let $D=2^k$, $m$ odd with $mD\le X^{1-\alpha}$,
both fixed across the distribution. Keep

* $K$, the first $k$ contact bits, equivalently $v-1\bmod D$,
* $Z=v\bmod m$, equivalently the tuple at all prime powers of $m$,
* $j$ in $N=h b(v)+2uv-2hDj$, where $b(v)$ is the one-apex reading.

Pad by trailing ones if needed, which leaves $b(v)$ unchanged.
Write $\mathcal H$ for Shannon entropy in nats. If
$L_X=\sum_{u\le C X^\alpha}1/u$ covers the allowed left range,
there is a constant $C'$ determined by the size bounds such that
$
 \mathcal H(h\mid u)+\mathcal H(K,Z,j\mid u,h)
 \ \ge\ \log(mD)-(\log X-\mathcal H(N))-\log(C'L_X).          \tag{2}
$
Indeed given $(u,h,K,Z,j)$ the possible $v$ lie in one class
modulo $mD$, with at most $C' X/(u mD)$ choices by the size bound.
Each determines the target. The chain rule now gives (2) since
$\mathcal H(u)-\mathbb E\log u\le\log L_X$, by comparison with
the probability mass proportional to $1/u$.

For uniform targets on any set of $\gg X/\log X$ primes in a lane,
the loss in (2) is only $O(\log\log X)$. With $j=0$ and binary inputs
on both sides, $\mathcal H(h\mid u)=0$. The right bits and odd residues
then require joint conditional entropy at least
$\log(mD)-O(\log\log X)$. In particular a small menu of slopes
cannot be compensated by repeating a single odd-place answer.
This necessity holds even if every witness has $G=1$.

The observation is invariant under a full [Rule 90 boundary](chan-pak-rule90-spine-faces.md#from-signs-to-absolute-differences).
Replace $K$ by the leftmost bit in each of the first $k$ rows of the
absolute-difference table on those bits. Row $i$ reads
$\sum_{a=0}^i\binom ia w_a\bmod2$. Its coefficient on $w_i$ is one,
so this change of coordinates is triangular and invertible.
Keeping just the final apex retains at most $\log 2$ nats. This is an
exact comparison of two observations on the same contact words.
It supplies no estimate for the prime sequence in Gilbreath's conjecture.

## 5. Many witnesses per possible error, in every binary class

**PROVED using the cited box construction.** Put $U=N^\alpha$,
$Y_*=N/U$ and retain $D$ from Section 1. Use the finer error coordinate
$
                e=(b-b_0)/2=(H-N)/(2h).
$
On the original tests this is $Dj$. We now prescribe $e\bmod D$
arbitrarily. Let $E$ be any real center with $|E|\le Y_*/100$.
For every residue $a\bmod D$, there is an integer
$
              e\equiv a\bmod D,\qquad |e-E|\le Y_*/D
$
with $\gg U^{0.258}$ **distinct right coordinates** realizing that
same error. Every pair has strong input tournaments with $G=1$,
a primitive left port, and a primitive formal right port. As before
the actual right port need not be primitive. The result at
$\alpha=1/4$ gives $\gg N^{0.0645}$ distinct witnesses for one
error in each of $2^{\lfloor(\log_2 N)/64\rfloor}$ classes.
A common $e$ need not give common actual height, since $h$ can vary.

Use the [content-one box result, fixed modulus one](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box)
at scale $U$, with $u\in[U/2,U]$ and $h/u\in[0.8,0.9]$.
The box construction is independent of the later choice of matching
target. It supplies at least $U^{1.258}$ distinct left ports. This
step is where having many heights at the same scale matters.

For each left port take $Y=N/(2u+3h/4)$ as before, and now use the
whole interval $Y\le v\le(1+1/200)Y$. It has $Y\asymp Y_*$,
$Y_*/3<Y<0.81Y_*$ and
$
  0.72<\frac{N-2uv}{hv}\le0.75.
$
Discard a power-of-two boundary if necessary and use the longer piece.
It contains $\gg D$ disjoint full dyadic intervals for $v-1$ of
a common length between $Y/(2000D)$ and $Y/(1000D)$. On each interval
the desired binary fraction
$
             \frac{N-2uv}{hv}+\frac{2E}{v}
$
lies between $0.6$ and $0.9$ and varies by less than $1/(100D)$
by differentiation. Set the first $k+4$ contact bits to the cell
containing its midpoint value. The slope estimate of Section 2 gives
$|e-E|\le Y_*/D$ uniformly for large $N$.

Use exactly the same progression modulo $7h$ as in Section 2.
Replace the right side of (1) by $(N-h)/2+ha$, forcing $e=a\bmod D$.
Only a bounded number of extra bits have been fixed, so Section 3
applies uniformly. In each interval there are $\gg Y_*/(UD^3)$
distinct $v$ with $G=1$. We apply the uniform lower bound to each
left port and interval separately. There is no independence assumption
across choices. Summing gives
$
  \#\{(h,u,v)\}\gg U^{1.258}D\,\frac{Y_*}{UD^3}
                     =U^{0.258}\frac{Y_*}{D^2}.
$
There are $O(Y_*/D^2)$ possible integer errors in the specified class
and interval. For a fixed $e$, the right coordinate $v$ determines its
binary word and $b$, hence $b_0=b-2e$. Then
$h=N b_0^{-1}\bmod 2v$ by formal primitivity and oddness.
Since $h\le U<2v$, this recovers $h$ and hence $u$ uniquely.
This proves the assertion about distinct right coordinates.

Taking $E=a=0$ gives many witnesses at one multiple of $D$.
The number of possible multiples still tends to infinity.
In probabilistic language we have a lower bound on the **mean**
number of witnesses per integer error, even in a window around
zero and after specifying the binary class. A lower bound on the
occupancy of the central integer would be stronger.

### What the Rule 90 restriction keeps

For comparison the [homogeneous Pascal tiling calculation](chan-pak-pascal-tiling-cuts.md#which-strong-one-apex-words-survive)
leaves only $10^r$ and $1^r0$ among strong one-apex words of order
at least six, allowing all Hamilton markings. In the indicated apex
rooting the second gives $h=u=2^r+1$ and fails primitivity, whereas
the first has $u=2^{r+1}-1$. Its primitive cases are exactly even $r$.
The [content calculation](chan-pak-pascal-tiling-cuts.md#a-precise-collapse-of-the-content-distribution)
gives $G=1$ for **all** those even $r$, strengthening the elementary
power-of-two subfamily in Section 1. For each of these left inputs
the right density theorem still works. But at any fixed dyadic scale
there are only boundedly many such left ports. If both sides are
restricted to homogeneous Pascal tilings there are only
$O((\log X)^2)$ positive height candidates at most $X$, since
$2uv\le X$. Keeping the entire invertible boundary of a binary word
and imposing a homogeneous recurrence on every tile are fundamentally
different operations.

## 6. Exact zeros in finite examples

**FINITE-EXACT.** The right and left words can be recovered just by
complementing the low-first digits of $v-1$ and $u-1$, respectively.
All four pairs in each two-row example use strong inputs with $G=1$.

| $N$ | $h$ | $u$ | $b$ | $v$ |
|---:|---:|---:|---:|---:|
| 1,360,763 | 5 | 7 | 43,541 | 81,647 |
| 9,525,341 | 5 | 7 | 449,771 | 519,749 |
| 1,000,000,021 | 2,681 | 3,253 | 81,919 | 119,947 |
| 7,000,000,147 | 49,705 | 50,049 | 35,509 | 52,299 |

These use unrestricted sizes in the same port identity. They do not
rely on the asymptotic window. The [checker](../04-computation/experiments/chan_pak_prescribed_partner_density.py)
verifies the words, all relevant odd primes, primality of the two
targets before multiplying by seven, small direct joins, the mixed
switch rank and the dyadic kernel.

    python3 -B 04-computation/experiments/chan_pak_prescribed_partner_density.py

**OPEN.** A count of admissible right inputs cannot be substituted
for the count at $j=0$. In particular the 63.813 percent is a
probability conditional on two specified arithmetic tests. It is
not a proportion of the exact partners realized at both coordinates.
