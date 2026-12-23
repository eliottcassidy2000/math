# Both signs at an integral inverse height with one common quintic gap

**PROVED.** Fix $0<\epsilon<1/2$. For some $\eta,\lambda>0$ depending on
$\epsilon$, every sufficiently large prime $p$ and every integer
$1\le q\le p^\lambda$ prime to the fixed product $M$ below admit
**one** gap multiplier $x\asymp p$ with the following properties.

* On each side of $p$ there are at least $p^{0.05\epsilon}$ distinct
  integers $N$ with $0<|N-p|<p^{1/2+\epsilon}$ and $N\equiv p\bmod q$.
  Every one gives the four **actual** strong tournament counts
  $N,N+480P_B(3)x,7N,7(N+480P_B(3)x)$.
* The same marked exterior gives pairs at gaps $480x$ and $1440x$.
  All six counts before multiplication by seven have no prime factor
  through $p^\eta$. Both contact weights and Nim sums are constant
  across both sides. The ordinary blocks include nontransitive fours.
* The exact inverse for $N=p$ is an odd **integer** $h_0$. On both
  sides the represented heights $h$ satisfy $h\equiv h_0\bmod 2q$.

Thus the same gap can serve a target and its sevenfold companion, with
a prescribed growing precision. The [transferred windows](chan-pak-transferred-windows.md)
keep different multiplicities and have a stronger single-window count.
Here the extra conditions concern the common third reading and both
signs in a single fiber. In fact the two specific placements below
leave an explicit empty interval about $p$. This also exhibits the
failure of an intermediate-value argument even when the marked apex
comparisons across the switched block agree bit for bit.

Use [adaptive gap notation and its finite tests](chan-pak-adaptive-gap.md).
For a terminal with triple $(\alpha_i,\beta_i,\gamma_i)$ put
$A_i=\alpha_i+\beta_i$ and $C_i=-2\alpha_i+\beta_i+2\gamma_i$.
Omit the subscript on the scaled lower nine $E_0+B$. Write
$z=P_B(3)$, using the [sevenfold blocks](chan-pak-spliced-independent-apices.md#the-certificate).
The other scaled terminal has $C'=C+480z$.
Use any fixed $M$ divisible by
$$
       30A\cdot18369\cdot13783\cdot
                \prod_{i\ne\text{scaled lower nine}} |A C_i-A_i C|.
$$
All these determinants are nonzero. We use in addition
$\gcd(A,C)=\gcd(A,C')=1$ and $\gcd(A,30\cdot18369\cdot13783)=1$.
The [checker](../04-computation/experiments/chan_pak_adaptive_gap.py)
includes these tests.

## 1. Two placements with the very same contacts

Use the adaptive construction for an internal word $L$ of digit
$P_L=t$, ordinary count $g_L=G_0=5^{k+r}$ and apex count $h_L$.
After it place a six-site letter $D$ and $b$ uncontacted singletons,
where $b$ is odd. These are still **before** the last site $\ell$ of
the two-apex construction. Both versions of $D$ have contact mask 15,
so their first four sites are marked. The starting index of the movable
four is zero or two, in zero-based order.

| start | $g_D$ | $f_D$ | $P_D$ | $Q_D$ | $S_D$ | $T_D$ | $E_D$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5 | 128 | 108 | 96 | 0 | 0 | 22 |
| 2 | 5 | 128 | 108 | 60 | 2 | 0 | 52 |

Put $G=5G_0$. The full word $L D 0^b$ has $S=0$ and
$$
 \begin{aligned}
 x&=2^b(128t+108G_0),\\
 h&=x+(Q_D-128)t+5h_L-E_DG_0,\\
 N&=Ah+\beta G+Cx .                                          \tag{1}
 \end{aligned}
$$
Indeed the zeros add $(2^b-1)P_{LD}+S_{LD}$ to $h_{LD}$, canceling
the dependence on $S_D$. In particular changing start 2 to start 0
adds exactly $36t+30G_0$ to $h$ at fixed internal word. The change
to any other endpoint is this same number times its own $A_i$.

## 2. Aim the gap before constructing the word

Choose odd $b$ within one of $(1/2-\epsilon/2)\log_2 p$. Use
$W=p^{\epsilon/2}$ and $n=\lfloor\log_2 W\rfloor$ for the adaptive
trial parameters $l,m,r,k$. In particular $G_0=o(W)$.
Choose $k$ as in §3 below. Take $t$ in the real interval defined by
$$
         45t\le \frac{(A+C)x+\beta G-p}{A}\le 52t .             \tag{2}
$$
Its endpoints are
$$
 \frac{p-(A+C)2^b108G_0-\beta G}
              {(A+C)2^b128-jA},\qquad j=45,52.
$$
They are $\asymp p^{1/2+\epsilon/2}$ and their difference is
$\asymp p/2^{2b}\asymp p^\epsilon$, with fixed positive multipliers.
Choose an integer interval of length $\lfloor W\rfloor$ inside.
Since $1\le h_L\le t+G_0$, the $Q_D=60$ side has
$(N-p)/A\le-11t$ and the $Q_D=96$ side has
$(N-p)/A\ge13t-o(t)$. Both distances are $O(t)$ in height,
which after multiplication by the fixed $A$ is eventually below
$p^{1/2+\epsilon}$.

We use [the decoder and character bound, §§2–3](chan-pak-adaptive-gap.md)
on this **translated** interval of $t$ values. The required changes
are as follows. The low-bit count depends only on the interval length.
The residual high chain is now longer and positive, of length
$O_\epsilon(n)$. The injectivity margin only increases. In the reverse
probability space with $s$ narrow trials, the residual $y$ ranges over
an interval of length at most $W/(2\cdot128^s)+5^{k+r}+2$ because
the suffix digit is below $2\cdot128^s$. The second term is negligible
by the radix budget there. The starting state in the character argument
was arbitrary. Hence outside $O_\epsilon(W^{1-\delta})$ values of $t$
the same conclusions on multiplicities and distribution apply to $h_L$.
This step uses the proof on short intervals. A global exceptional count
in terms of $p$ alone would not suffice.

## 3. Make the inverse integral and remove the local obstructions

First require
$$
                 x\equiv(p-\beta G)C^{-1}\pmod A .               \tag{3}
$$
This gives the integer $h_0=(p-\beta G-Cx)/A$, odd by parity.
At every prime of $A$ the lower scaled count is already a unit.
After multiplying the other scaled count by $C$ its residue is
$C'p-(C'-C)\beta G$. At the primes dividing $\beta$ this is
nonzero. Elsewhere it forbids at most one class of $k$ modulo the
order of five, or none if the coefficient vanishes. The
[order budget of §4](chan-pak-adaptive-gap.md#4-put-all-six-heights-through-the-same-sieve)
gives an allowed $k$ in the same 4096 consecutive choices. It depends
only on $p,r$ and the constants, so this choice precedes the real
placement.

Also set $x=0$ modulo $18369\cdot13783$ and $x=1$ modulo five.
These are compatible with (3). They secure the constant forms of
the unscaled terminals, since their $\beta_i$ are units at the primes
of $A_i$. The moduli are odd.

For each prime of $q$, imposing $h=h_0\bmod q$ forces the scaled
lower value to be $p$ there. Each other form multiplied by $A$ is
then congruent to
$$
      A_i p+(A\beta_i-A_i\beta)G+(A C_i-A_i C)x .
$$
Thus each forbids just one residue of $x$ at the prime. Avoid the at
most five residues, possible since all these primes are at least seven.
Lift arbitrarily at higher powers. All these prescriptions on $x$
are prescriptions on $t$ by (1), since the slope is a power of two.
They define one progression with modulus at most a fixed constant
times $q$. Take $\lambda$ so small that $\gg W/q$ integers in it
remain after the translated exceptional set is removed. Choose one
such $t$, fixing $x$ on **both** sides.

At five, all six forms vanish precisely for $h=2x\bmod5$.
By (1) this would require $Q_D-128=128\cdot2^b\bmod5$, since
$t$ is a unit. The two left sides are $3,2\bmod5$, whereas the
right side is $1$ or $4$ for odd $b$. At three the two $h$ values
agree, since their difference is $36t+30G_0$. The two odd unscaled
forms are units already. Each remaining pair forbids at most one
residue of $h$. As in the adaptive proof, freeze a common wide class
modulo three, then set two internal 108 switches. Their nonzero
increments modulo three persist under multiplication by five in (1).
This leaves a common class of weights and Nim sums for the two sides.

## 4. Do the last sieve separately on the two sides

Fix a wide choice in that class. For each placement separately impose
$h=h_0\bmod q$ on the internal 10 switches, with the same most frequent
Nim class. The required residue of $h_L$ is unique because of the
coefficient five. The character bound gives a proportion
$(1+o(1))/q$ on each side. There is no demand that the same final
switches solve both congruences. For squarefree sieve divisors $d$
away from $30q$, use (4) of the adaptive proof at $qd$. Conditional
errors are $O(qdW^{-c})$ after summing the forbidden classes.
At most six classes per prime are excluded. Choose the exponents
for $q$ and the sieve level small enough to sum these errors with
power saving. The same dimension-six sieve leaves positive mass
through $p^\eta$ on each side. This uses a fixed $\epsilon$.

The different wide choices give distinct $h_L$ even with differing
narrow resolutions. Thus there are at least $W^{0.12}$ choices per
side before weakening the exponent. Since both $h,h_0$ are odd we
obtain the two congruences modulo $2q$ claimed at the start.
The common target quotient
$$
                        \frac{N-p}{2Aq}=\frac{h-h_0}{2q}
$$
has both signs. Within these two placements its absolute value is
bounded **below** by $5t/q$ for large $p$. This locates exactly why
the construction cannot yet force zero. A further move must fill the
interval left by the two placements or choose a different center.

## 5. A legal switch with two prime lower endpoints

**FINITE-EXACT, with an identity at all lengths.** Here the goal is
two different *prime* lower endpoints at the same gap. Use an initial
chain of digit $t$ with no adjacent ones, beginning in one, with bit
length divisible by eight. Take the two six-site letters of digit 10
in [the narrow alphabet](chan-pak-adaptive-gap.md#3-cancellation-at-a-fixed-integer-gap-even-after-nim-filtering).
Use the same resolution twice, separated by two uncontacted singletons.
The two resulting fourteen-site profiles are
$$
       (25,65536,5170,48967,0,25,1280),\qquad
       (25,65536,5170,58273,0,25,560).
$$
Append three further uncontacted singletons. In the first row the
six-bit words are $000010$ or $010000$. The two added ones are at
relative positions $5,13$ or $2,10$. Because the prefix length is a
multiple of eight, either pair has absolute XOR eight. The second
apex only wins at $\ell$. Thus both contact rows are legal and both
weights and Nim sums agree. The ordinary four moves inside each
six-site letter as well. This is a change of the internal tournament
in addition to a change of the marking.

In either resolution $x=8(65536t+5170)$. By the same ordinal calculation,
the higher endpoint exceeds the lower at **either** scaled terminal
by $A(9306t+720)$. For
$$
             t=2148148266,\qquad x=1126248358125968
$$
the two scaled lower endpoints are distinct **180-digit primes**.
Their coefficient rows are
$$
 \begin{aligned}
  &(-1161804974324977,2216940100052952,2252496716251936),\\
  &(-1141814306560861,2236930767817068,2252496716251936).
 \end{aligned}
$$
Each contracts with $(809b_1,17560b_2,177435b_3)$.
Both primes, both upper endpoints and all four septuples are realized.
No primality is asserted for the upper endpoints.

For the common-mask placements of §1 alone, take a chain of digit
$t=690752$ and $b=1$. This gives $x=176832728$ and two **173-digit
prime** scaled lower endpoints, with all the same transfers.
The mask 15 in this latter example has adjacent ones.

Run `python3 -B 04-computation/experiments/chan_pak_adaptive_gap.py`
with PARI/GP to print the primes, verify them with `isprime`,
and check the finite gap and digital identities.
