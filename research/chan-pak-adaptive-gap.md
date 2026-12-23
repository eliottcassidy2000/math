# Moving six ordinary heights above an exact prescribed gap

**PROVED with finite letters.** There are absolute $\delta,\eta>0$
with the following property. In every sufficiently large band
$[X,2X)$, outside a set of $O(X^{1-\delta})$ integers, take **any**
positive integer $x$ in the band coprime to
$$
                  5\cdot17\cdot53 .
$$
There are at least $X^{0.12}$ distinct choices of the first endpoint
in each of the following three pairs of ordinary Hamilton counts.
Each choice gives **all three pairs together** on the same marked
exterior. In the third row both sevenfold partners are also realized.
All six base counts have no prime factor through $X^\eta$.

| terminals in the two-apex construction | exact gap |
|---|---:|
| the two strong nines $E_0,E_1$ | $480x$ |
| the two tens $C+D,I+E$ | $1440x$ |
| the nines followed by the lower sevenfold block $B$ | $480P_B(3)x$ |

All hosts are strong, have $O(\log X)$ vertices and have counts
$\asymp X$, with fixed constants. The two apex contact weights and
Nim sums of their one-based positions can be fixed across these
choices. Only the contacts on the ordinary sites before the terminal
are counted, including the last singleton. The sites retain their
ordinal order with local labels inside each four as specified below.
The construction permits adjacent ones. For the fully legal two-row
problem see [the first localized switch](chan-pak-localized-nim.md).

In particular the exceptional estimate applies to **prime gap
multipliers**. Primality of $x$ does not imply primality of a height.
The same construction before sieving controls the lower endpoint
modulo every sufficiently small power-sized modulus away from fixed
primes, still at the **specified integer** $x$. We give the precise
version in §4. A [two-sided consequence at every prescribed prime](chan-pak-same-gap-bracket.md)
makes the inverse height integral and brackets it inside one gap fiber.
**OPEN.** This does not place an endpoint at a prescribed prime $p$.

**Inheritance and boundary.** The [last win](chan-pak-last-win.md)
encodes the prescribed gap with a single chain, leaving the carry
cost determined. The [unrestricted two-row bound](chan-pak-quintic-fiber-bound.md)
also limits that grammar over all widths. We allow ordinary sites
inside the coefficient calculation to form ordinal sums of singletons
and strong fours. Use the [corrected exterior formula](chan-pak-spliced-independent-apices.md#the-attachment-and-its-three-coordinates),
the [odd and even quintic substitutions](chan-pak-quintic-gaps.md)
and the two **opposite** coordinates of the
[ordinal selector](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word).
The mechanism is to read the requested coordinate backwards and the
distinctness certificate forwards. The [fixed-coordinate edits](chan-pak-fixed-coordinate-edits.md)
already move one coordinate. The new issue is placing edits while
keeping the other coordinate at a preassigned integer.

## 1. Opening the chain without changing the third reading

Let $A$ be a tournament with a marked contact set. Write
$(g,f,P,Q,S,T,E)$ for its ordinal profile. Here $g,f$ count full paths
and ordered path pairs covering $A$ with empties allowed. Of these
pairs $P$ counts a second path starting at a contact and $Q$ a first
path ending outside the contacts. $S,T$ count full paths ending at a
contact and starting outside the contacts respectively. $E$ counts
pairs with the first ending and second starting at contacts. Set
$h=g+P-S-E$, the Hamilton count after adding the contact apex.

Use $A$ followed by one ordinary site $\ell$ in the two-apex splice.
Apex $a$ beats the contacts only, $b$ beats $\ell$ only, and $a\to b$.
All ordinary sites beat the terminal, which beats both apices.
The coefficient row on any nonempty terminal with triple
$(\alpha,\beta,\gamma)$ is
$$
       (h-2P,\ h+g+S+P,\ 2P).                                \tag{1}
$$
Indeed use the two orders of the apices and their three path gaps.
Paths in a gap are now ordered paths of the assigned sites. The last
ordinary site must end its gap. In the corrected coefficient expansion
the contributions are
$$
 \begin{array}{c|rrr}
   ab&g-E-P-S&g+2P-E&P\\
   ba&0&g&P .
 \end{array}
$$
For the third entry the gap starting after $b$ is just $\ell$ and
the two other ordinary paths give $P$. In the $ab$ second entry,
the empty middle contributes $g$, the empty last gap permits
$\ell$ in either earlier gap, giving $2P$, and the forbidden end at
$a$ costs $E$. In the first entry the empty last gap costs $E+P$
and the empty middle with $\ell$ last costs $S$. Both later gaps
empty give $g$. In order $ba$ the only additional contribution is
the empty last gap with $\ell$ alone in the middle. This proves (1).

Prescribe $P=x$. The answer becomes
$$
  L=(\alpha+\beta)h+\beta(g+S)+(-2\alpha+\beta+2\gamma)x.       \tag{2}
$$
The last site **of $A$** will be a singleton with contact $a_0=x\bmod2$,
so $S=a_0g$. The first site will be a contacted singleton. It reaches
all later ordinary vertices and the terminal, which reaches it via
$a$. The other apex reaches $\ell$. This proves strength.
The row (1) gives the three gaps and the
[sevenfold multiplication](chan-pak-spliced-independent-apices.md#the-certificate).
The bounds on size follow from $h\le g+x$, $g=o(X)$ below and the
$2x$ three-run patterns, each admitting a nonempty cover of each
terminal by three paths.

## 2. An adaptive decoder and a large integer fiber

For ordinal concatenation the first two products multiply and
$$
        P_{AB}=f_B P_A+g_A P_B,\qquad Q_{AB}=g_B Q_A+f_A Q_B .
$$
A binary chain of $w$ sites realizes every $P$ in $[0,2^w)$ by its
contact bits in big-endian order, with $g=1,f=2^w$.
A different letter of the same $f$ has $w-1$ sites with one movable
four of outgoing masks $(2,12,9,1)$ and otherwise singletons. It has
$g=5$. Denote its digit by $d=P_B$.

Read from the right, with residual $y$ and $j$ fours **still to
place**, initially $x$ and $K$. To use a four at width $w$ the
only candidate digit is
$$
     d=5^{1-j}y\bmod 2^w,\quad 0\le d<2^w .
$$
When allowed, replace $y$ by $(y-5^{j-1}d)/2^w$ and decrement $j$.
Otherwise use the chain digit $5^{-j}y\bmod 2^w$ and replace $y$ by
$(y-5^j d)/2^w$ with this latter digit. First use one compulsory
chain bit for $a_0$. Proceed with the two portions below, finishing
each quota exactly. Successive trials on uniform low bits give fresh
uniform candidate digits. Indeed for any fixed lower residue, increasing
the input by the product of the widths already read (in radix units)
increases the residual by one. This remains true through every fallback.

Put $n=\lfloor\log_2 X\rfloor$.

* **Width seven.** Use up to $l=\lfloor0.003 n\rfloor$ trials to
  place $k$ fours, stopping at the quota. Here
  $\lfloor l/100\rfloor\le k<\lfloor l/100\rfloor+4096$.
  Only digits 10 and 108 are allowed. This portion controls residues.
* **Width fourteen.** Use up to $m=\lfloor0.059 n\rfloor$ trials to
  place $r=\lfloor0.99 m\rfloor$ fours. Allow every available digit,
  stopping at the quota. This portion gives the many distinct endpoints.

Take $K=k+r$. At all times the total radix $D$ used satisfies
$$
         \log_2(D5^K)\le1+7l+14m+K\log_2 5<0.99n
$$
eventually. If the placed suffix has profile digit $P_s$ then
$x=Dy+5^j P_s$ with $0\le P_s<D$. Thus the final high chain encoding
$y$ is nonempty and starts with a one. These bounds also allow replacing
the interval distribution by uniform low bits for the trial estimates,
with exponentially small additive error.

**Finite alphabet.** At width fourteen let $b_d$ be the number of
distinct $Q$ at digit $d$, counted over the ten placements and all
contact masks on thirteen sites. The histogram is

| $b_d$ |0|1|2|3|4|5|6|7|8|9|10|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| digits |14|124|784|2394|4272|4572|3028|1050|138|6|2|

Thus success probability exceeds $0.99$ and the mean of
$\log_2 b_d$ conditional on success exceeds $2.13$. At width seven
the probability is $1/64>1/100$. By exponential concentration of
bounded independent trials, except on a fraction $2^{-\Omega(n)}$
both quotas are met and the first $r$ successful wide digits have
$\sum\log_2 b_d\ge2.10r$. For the last assertion one may continue
an independent stream beyond the cutoff before testing the stopping
condition. These estimates hold simultaneously for every allowed $k$.

Choose one representative per $Q$ in each wide digit. This gives
$\ge2^{2.10r}$ choices. We can fix total contact weight and Nim sum
across them by losing only $O(n^2)$ in multiplicity. Fix a most
frequent such class. The right-hand narrow portion has a fixed number
and order of ordinary sites, independent of the wide choices.

**Injectivity.** At a first differing letter, $Q/g$ of the remaining
word reduces to $Q_i/g_i$ modulo $f_i$, since all denominators are odd.
Different $Q_i$ at that position are distinct modulo $f_i$ because
$0\le Q_i<f_i$. Remove the common prefix using the displayed recurrence.
This distinguishes $Q$ of the whole suffix after the high chain, for
all choices including the binary switches below. Let this suffix
have product $f=D,g=5^K$. The error formula for
$h-PQ/f$ in the [ordinal proof](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
gives $h_s=P_s Q_s/D+O(n5^K)$. Joining the common high chain $H$
using $h_{Hs}=5^K(h_H-1)+h_s+yQ_s+S_H T_s$ gives
$$
             h=5^K(h_H-1)+(x/D)Q_s+O(n5^K).
$$
Since $x/D\gg n5^K$ with an exponential margin, all these heights
are distinct. The same is true of each (2), as $g,S$ are fixed.
Here $2.10\cdot0.99\cdot0.059>0.122$, leaving room for logarithmic
losses in the final exponent.

## 3. Cancellation at a fixed integer gap, even after Nim filtering

A narrow success has two resolutions. Use zero-based starts for the four,
and a mask whose low bit refers to the first ordinary site of the letter.

| $d$ | start | mask | $Q$ | $E$ |
|---:|---:|---:|---:|---:|
|10|0|16|91|0|
|10|1|2|109|0|
|108|0|15|96|22|
|108|1|29|78|36|

All have $S=0$. At 10 both have $T=5$ and at 108 both have $T=0$.
Each switch preserves contact weight and both boundary readings.
For a letter with preceding part $L$ and following part $R$,
the height change is
$$
         \Delta h=g_R(P_L\Delta Q-g_L\Delta E).                  \tag{3}
$$
This follows directly from the ordinal identity for $h$. Changes at
different sites add, since every $g_L,P_L,g_R$ is fixed before resolving
any switches. In particular the height increments at the 10 sites are
$18\cdot5^{K-1}P_L/g_L$. The rightmost success and all 108 sites
can be frozen arbitrarily. Use fair independent switches at the remaining
10 sites, and fix the most frequent value of their contribution to the
contact Nim sum. That class has probability $\gg1/n$. Its definition can
be made independently of the high choices, since all positions are fixed.

**Claim.** Outside another $O(X^{1-\delta})$ exceptional set, under
these choices at every $q\le X^\lambda$ coprime to 30 one has
$$
        \Pr(h=b\bmod q)=1/q+O(X^{-c})                          \tag{4}
$$
uniformly in $b$ and in every wide resolution, for absolute
$c,\lambda>0$. Here the constants may shrink. The same exceptional
set works simultaneously for all the allowed $k$.

**Fourier reduction.** For a nonconstant character of reduced conductor
$q$, the absolute square of the switch average, with any additional
Walsh signs on the switches, is bounded by
$$
         \prod_{\text{10 sites used}}
             \Psi(b R_i/q),\qquad
   R_i=P_L/g_L\bmod q,\quad \Psi(t)=7/8+\cos(4\pi t)/8,          \tag{5}
$$
where $b$ is a unit absorbing $18\cdot 5^{K-1}$ and the frequency.
Indeed each sign gives a squared cosine or sine at angle $\pi bR_i/q$.
Both are at most $1-\sin^2(2\pi bR_i/q)/4$. The rightmost success, if
omitted, costs at most $4/3$ on including it in the product. Walsh
inversion on the contact XOR has total absolute coefficient one for
its indicator. Normalization by the chosen class therefore costs only
$O(n)$ on the unsquared bound. Importantly, (5) uses no other data
about $L$.

**Reverse the probability space.** Fix the number $t$ of narrow
trials used before stopping, $k\le t\le l$. Ignore the first low
singleton for the moment. Read the trials from high to low. Start
with the integer $y$ left after those $t$ trials and ordinary product
$5^r$ of the high part. Each candidate in $0,\ldots,127$ gives one
name. Candidates $10,108$ use a four. For a chain digit $d$ the
candidate for a four was $5d\bmod128$. Therefore the two excluded
**chain** digits are $10/5,108/5\bmod128$. The trial alphabet, with
its 128 names, is
$$
 \{(1,d):0\le d<128,\ 5d\not\equiv10,108\bmod128\}
                       \ \cup\ \{(5,10),(5,108)\}.             \tag{6}
$$
In particular it is the **candidate** digit which is uniform.
From an entering state $R_i$ a name $(g_i,d_i)$ gives
$$
                    R_{i+1}=(128R_i+d_i)/g_i \pmod q .
$$
Every actual $x$ stopping at $t$ determines one such sequence, $y$
and the low bit, which reconstruct it uniquely. Since
$0\le y\le 2X/(2\cdot128^t)$, summing any nonnegative product (5)
over those $x$ and dividing by $X$ costs at most a constant times
the largest expected product for **independent uniform** names (6)
with arbitrary initial state. This drops the stopping and quota
conditions in an upper bound. It also explains why independence
need not be assumed *after* restricting to a particular gap.

**Uniform decay of the expected product.** For large $q$ take
$m_0=\lfloor\log_{128}q\rfloor$. Use groups of $3m_0$ mixing trials
and $m_0$ test trials. Discard the mixing factors for an upper bound.
For any entering state, after $a=3m_0$ mixing sites the resulting
state mod $q$ has mass at most $2(a+1)/q$ at each value. To see this,
for a fixed number $j$ of successes it equals
$$
                  (128^a R_{\rm in}+P_{\rm mix})/5^j .
$$
The words with that $j$ have **distinct** integers
$0\le P_{\rm mix}<128^a$. Recover each final name successively by
the low-digit rule given the remaining $j$. When $j=0$ only chain
names are possible. Thus at most $128^a/q+1$ such integers give
any one output per $j$. Sum and divide by $128^a$.

For fixed test names each tested state is affine in the state entering
the test portion, with slope $128^i/5^{s_i}$ at zero-based site $i$,
where $s_i$ counts prior test successes. These slopes have no nontrivial
signed relation modulo $q$ with coefficients $0,\pm1$. On clearing a
common $5^{s_{m_0-1}}$ the positive integers grow by a factor at least
$128/5$, the last is $128^{m_0-1}$ and their sum is less than $q$.
Thus under a uniform entering state only the constant term of the
product of (5) survives. The frequency $2b$ is a unit. Each test
site is a 10 with probability $1/128$, so the expected group factor
for any incoming state is at most
$$
          2(3m_0+1)(1-1/1024)^{m_0}.
$$
This is exponentially small in $m_0$ above an absolute threshold.
For the finitely many smaller conductors use pairs of trials. Force
the first to be a chain with digit 0 or 1 and the second to be a 10.
At least one of the two resulting tested residues is nonzero, giving
strict contraction uniformly over this finite list. All estimates are
uniform over the starting state, so conditioning group by group gives
$\exp(-\Omega(t))$ when $\log q$ is a sufficiently small multiple
of $k$. The possible incomplete last group costs a bounded fraction
of the length.

Sum over $t$ and the quotas, then use Markov's inequality and a union
bound over the $O(X^{2\lambda})$ frequencies and moduli. Choosing
$\lambda$ sufficiently small leaves exponential decay in $n$ both
for the exceptional fraction and for the character bounds outside it.
Fourier inversion after the Walsh restriction gives (4).

## 4. Put all six heights through the same sieve

Let $A_i=\alpha_i+\beta_i$, $C_i=-2\alpha_i+\beta_i+2\gamma_i$ for
the six terminals. Disregarding roughness, (4) makes **any one**
endpoint uniformly distributed to the same accuracy at all the
moduli there coprime to its $A_i$. In particular, at fixed $x$, any
desired lower endpoint residue is attained, with the other endpoint
at the prescribed integer distance. There is no independence claim
between the six endpoints. In fact at fixed $x,K$ all six are on one
affine line by (2).

For the sieve we need every constant form modulo a prime to be a
unit. Write $(b_1,b_2,b_3)$ for the lower multiplier readings. The
three possible leading coefficients are
$$
 18369=3^2\cdot13\cdot157,\quad 13783=7\cdot11\cdot179,\quad
 A_*=809 b_1+17560 b_2.
$$
At 3 the first pair reduces to the nonzero $(1+a_0)5^K\beta_i$.
At 17 and 53 the third pair reduces to $2\gamma_i x$, a unit by
the hypothesis and certificate. Every other odd prime dividing
$A_i$ has $\beta_i$ a unit. At these places a forbidden equation is
$$
                  (1+a_0)\beta_i 5^K+C_i x=0 .
$$
There is at most one excluded class of $k$ per endpoint modulo the
order of 5. If $C_i$ vanishes there is none. Here is the budget.

| prime | order | upper bound on classes |
|---|---:|---:|
| 7 | 6 | 1 |
| 11 | 5 | 2 |
| 13 | 4 | 1 |
| 157 | 156 | 2 |
| 179 | 89 | 2 |
| 11579 | 5789 | 2 |
| 529129 | 132282 | 2 |

After removing $17,53,11579,529129$ from $A_*$ the remaining factor
is below $2^{380}$ and coprime to $\prod_{i=1}^{4999}(5^i-1)$.
Thus it contributes at most 32 more primes of order at least 5000.
The total of the class bounds divided by their orders is below 0.87
and there are at most 76 classes. A choice among 4096 consecutive
quotas therefore works, for every $x$ in scope. These tests use no
primality assumption on the remaining factor.

At 5 all six forms vanish just when $h=2x$ modulo five, since
$5\mid g$. Choose the **rightmost** narrow switch to avoid this.
In (3), $g_R=1$, $5\mid g_L$ and $P_L$ is a unit since
$x\equiv f_i f_R P_L\bmod5$. Both switches have $5\nmid\Delta Q$.
Every other narrow switch leaves this residue unchanged. At 3 the
four remaining forms have at most two forbidden values of $h$, since
both gaps vanish modulo three. Use two 108 switches other than the
rightmost to reach any value of $h$ mod three, by (3) and
$\Delta E=14$. There are enough such sites except on another
exponentially small fraction, by concentration among the first $k$
successes. The 10 switches other than the rightmost success preserve
both choices. To keep the choices literally common
across all wide words, additionally fix $h\bmod15$ with narrow
switches initially in their first resolution, at cost at most 15 in
the size of the chosen wide class. Equation (3) then gives identical
corrections in the whole class. All heights are odd by tournament
parity.

At each prime $\ell\ge7$ at most six residues of $h$ are forbidden.
For squarefree $d\le X^\lambda$ supported there the density of the
simultaneous exclusions at all its primes differs from the product
of their local densities by $O(d X^{-c})$ by (4) and CRT. The errors
sum with a power saving after decreasing the level exponent. Mertens'
product estimate gives sieve dimension at most six. Apply the
[fundamental lemma](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf)
as in the [carry sieve](chan-pak-carry-sieve.md#2-sieving-the-complementary-block).
A fraction $\gg(\log X)^{-6}$ survives through $X^\eta$ for some
fixed $\eta>0$ in every retained wide choice. Select one survivor
per wide choice. Section 2 proves the claimed $X^{0.12}$ distinct
heights even after all the polynomial-in-$n$ losses.

**The missing integer.** With $p$ specified the third pair requires
$$
   h=\frac{p-\beta_i(1+a_0)5^K-C_i x}{A_i}
$$
as an integer of the represented height set, not only as a residue.
Changing the terminal orientation, the ordinary blocks or the nominal
gap changes this inverse problem. For one fixed exterior family
the real interval between consecutive represented heights can still
be large. Neither the exceptional-set estimate in $x$ nor (4)
controls membership at this last integer. The new freedom moves a
whole pair while preserving its difference and the factor seven.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_adaptive_gap.py`
at the repository root. The [checker](../04-computation/experiments/chan_pak_adaptive_gap.py)
enumerates the finite alphabet and the local order tests, compares (1)
to direct host counts and runs the two-way decoder on finite inputs.
For the ordinal product, start with the first nonempty letter.
Prepending a formal empty profile to the formula for nonempty letters
would set the initial statistic $T$ to zero, losing the $S_L T_R$
term at a later join. The two placements in the bracket test detect
that loss. The asymptotic statements use the arguments above.
