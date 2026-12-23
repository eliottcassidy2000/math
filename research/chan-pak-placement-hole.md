# A third placement and an interval missed at every product

The final result (4) allows *any number* of ordinary components of
orders through five. It keeps the scaled terminal and the apex that wins
only at the last ordinary site. The first result gives the larger hole
available when the product is fixed.

**PROVED.** In the [same-gap bracket](chan-pak-same-gap-bracket.md)
we may choose the parameters so that **every** strong exterior with the
same $x,G$, built as any ordinal word in the singleton and the ordinary
four, satisfies
$$
                         |N-p|>At .
$$
This permits arbitrary contact masks, arbitrary lengths, and arbitrary
grouping into larger letters from this alphabet. It holds simultaneously
with both signs, the common Nim class and all the sieve conclusions of
the bracket. In fact, an exact hit with the same $x$ in this alphabet
would require changing the ordinary vertex count by at least
$765780496$. This obstruction is specific to these selected gaps.

## Reverse the integer and the real reading together

Use the [ordinal profiles](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
$(g,f,P,Q,S,T,E)$ and $h=g+P-S-E$. For a word set $R=P/g$ with
odd denominator and $d=1-Q/f\in[0,1]$. The empty word has $R=0,d=1$.
If the final tile has readings $(g',f',u,v)$, the two rules are
$$
 R_{\rm before}=(g'R-u)/f',\qquad
 d=(f'-g'-v+g'd_{\rm before})/f'.
$$
An inactive tile has no contacts and scales $d$ by $g'/f'$.
An active singleton has $u=1$ and sends $d$ to $(1+d)/2$.
The four has $(g',f')=(5,32)$ and uses the masks in the
[adaptive checker](../04-computation/experiments/chan_pak_adaptive_gap.py).
Every active tile gives $d\ge5/32$.

For $n$ ordinary vertices and $K$ fours we have $g=5^K$,
$f=2^{n+K}$. The first tile must be active for strength, since
otherwise it dominates all the other vertices in this construction.
Thus $5/32\le x/f<1$ by the ordinal product rule for $P=x$. Hence
$g\le f^{\log_{32}5}=O(x^{0.465})$, $n=O(\log x)$.
Take $b\ge3$ and write
$$
 x=2^b(128t+108G_0),\quad G=5G_0=5^{K_*},\quad
 \tau=t/G_0,\quad U=2^{b+7}d .
$$
As $v_2(x)=b+2\ge5$, the last tile is inactive, by the nonzero
digits $u<f'$ and odd preceding product. Thus $S=0$. The ordinal
estimate $h=PQ/f+O(ng)$ gives
$$
              (x-h)/t=U(1+108G_0/(128t))+O(ng/t).                \tag{1}
$$
The bracket gives $x\asymp p$, $t\asymp p^{1/2+\epsilon/2}$ and
$G_0=o(t)$, so the additive error tends to zero uniformly.

## The last active tile

First impose $g=G$. Strip all final inactive tiles with combined
$f$ equal to $2^l$, including $m$ inactive fours. If the rightmost
active digit is $u$ with $a=v_2(u)$, then $l=b+2-a$. Indeed
$R=2^{b+2}(32\tau+27)/5$, and the active tile gives valuation $a$.
An active singleton gives $U\in5^m[16,32]$. For a four we obtain
$$
 u\equiv27\cdot 2^a5^m\bmod32,\qquad
 U=5^m2^a(27-v+5d_{\rm before}).
$$
Thus $m\ge2$ gives $U\ge125$. Here is the full remaining four table.

| mask | $u$ | $v$ | $2^a$ | $m$ | interval for $U$ |
|---:|---:|---:|---:|---:|---|
| 2 | 7 | 22 | 1 | 1 | $[25,50]$ |
| 3 | 12 | 15 | 4 | 0 | $[48,68]$ |
| 5 | 14 | 14 | 2 | 1 | $[130,180]$ |
| 6 | 16 | 16 | 16 | 0 or 1 | $5^m[176,256]$ |
| 14 | 22 | 7 | 2 | 0 | $[40,50]$ |
| 15 | 27 | 0 | 1 | 0 | $[27,32]$ |

Already $50<U<51+1/8$ is impossible for **every** $\tau$. Only
mask 3 could work, and its preceding $R=3+4\tau$ is odd, forcing
an active tile and $U\ge48+20(5/32)$.

Now require $\tau\equiv2\bmod16$. This excludes the much larger
interval $47.5<U<63$. To see this, a preceding state $R'$ can end
in a four only when $5R'$ matches some digit $u$ modulo 32.

* For mask 3, $R'=3+4\tau\equiv11\bmod64$. The digit 23 is absent.
  Removing the forced active singleton leaves $R'\equiv5\bmod32$,
  and 25 is absent too. Hence $d_{\rm before}\ge3/4$ and $U\ge63$.
* For mask 14, $R'=1+2\tau\equiv5\bmod32$. The forced active
  singleton leaves residue 2 modulo 16. Both 10 and 26 are absent,
  so the next singleton is inactive. Thus $d_{\rm before}\le3/4$
  and $U\le47.5$.
* For mask 2, $R'=4+5\tau\equiv14\bmod16$. The options are an
  inactive singleton or a four with digit 6 or 22. Their upper
  bound on $d_{\rm before}$ is $25/32$, giving $U<45$.

Choose the bracket with $49\le(x-h_0)/t\le51$ and
$t\equiv2G_0\bmod16$. The shorter real interval still has length
$\asymp p^\epsilon$ and contains the required translated interval.
The added class is fixed before choosing $t$, coprime to all the
odd congruence moduli there. The factor 16 costs only a constant
in the exceptional-set comparison. All later sieve steps apply.
By (1) either $(x-h)/t\le47.5+o(1)$ or $(x-h)/t\ge63-o(1)$.
Since $N-p=A(h-h_0)$ for $g=G$, this proves the stated separation.

At other products the same $x$ and $N=p$ require
$A\mid\beta(5^K-5^{K_*})$. Both 11579 and 529129 divide
$A/\gcd(A,\beta)$ and the respective orders of five are 5789 and
132282. Thus $K-K_*$ is a multiple of their least common multiple
765780498. But $x<f\le32x/5$ allows a change of at most two in
$n+K$, proving the vertex bound. We treat remote products and other small modules below.

## Constructive side of the same test

For any internal $L$ of product $G_0$ and digit $t$, substitute an
active singleton, mask 14 on a four, and $b+1$ inactive singletons
after $L$. This preserves $n,G,x$ and the total number of contacts,
since $2^{b+1}(32(2t+G_0)+22G_0)=x$. It gives exactly
$$
                        U=45+5d_L .
$$
If $L$ ends in $j$ singletons, let $r$ reverse the low $j$ bits of
$\tau$ with leading zeros retained. Then
$45+5r/2^j\le U\le45+5(r+1)/2^j$, by the two singleton rules.
Every such cell can occur as the gap varies, simply by appending
the desired bits to any strong-compatible prefix starting active.
At fixed gap those low bits are prescribed. This explains how a
third placement reaches inside the original separation and why
recursively varying the suffix still need not reach the center.
No common Nim class or roughness is asserted for this substitution.

## Excluding every product at once

**PROVED.** There is a simultaneous choice of the bracket with
$49\le (x-h_0)/t\le51$ and $\tau\equiv2\bmod16$ such that **every**
strong exterior made from arbitrary singleton and ordinary-four
tiles at this same $x$, regardless of product or vertex count, has
$$
                   |N-p|\gg At/(\log p)^{1/(1-s)},
 \qquad 2^{-s}+(5/32)^s=1.                                     \tag{2}
$$
Here $0<s<0.59$, so the exponent is less than $2.44$.
The stronger $At$ separation at the original product still holds.
The same statement for the companion compares $7N$ with $7p$.
The key is to choose the real position *after* discarding the
backward intervals of all products. This gives no exclusion at a
different $x$.

### A small covering at fixed low bits

Fix the residue of any state $R$ modulo $2^{5D}$. For words with
at least $D$ tiles, the last singleton, if used, is forced by parity.
The last four, if used, is also forced, since the sixteen digits $u$
are distinct modulo 32 and $u\equiv5R\bmod32$. Taking either step
costs at most five bits of precision. The possible real $d$ values
are covered by the images of $[0,1]$ under these branches. Their
contraction factors are $1/2$ and $5/32$, respectively.

For $0<\rho<1$ take $D=\lceil\log_2(1/\rho)\rceil$. Stop each branch
at its first interval of length at most $\rho$. Every surviving
interval has length greater than $(5/32)\rho$, and all have stopped
by depth $D$. The sum of the $s$-powers of lengths never increases,
by the defining equation in (2). Hence at most
$(32/(5\rho))^s$ intervals of length at most $\rho$ suffice. This
uses injectivity of digits *within* a tile type. It permits arbitrary
collisions between words of the two types.

### Keep all products while choosing the real position

Take $\rho=c(\log p)^{-1/(1-s)}$ for a sufficiently small fixed
$c>0$. After choosing $G_0$, prescribe
$t\equiv2G_0\bmod 2^{5D+5}$. This costs only a power of $\log p$.
There are $O(\log p)$ candidate exponents $K$ by $f\le32x/5$.
For each, strip the final inactive tiles as before. The formulas for
$U$ and $l=b+2-a$ are unchanged. Only $m=0,1$ need be considered
for $U\in[48,52]$. For an active digit $u$ with tile products $g',f'$,
the state just before this tile equals
$$
 R_{\rm before}
      =\frac{g'2^a5^m(32t+27G_0)5^{-K}-u}{f'} .
$$
The prescribed bits determine its residue modulo $2^{5D}$ or exclude
the choice. This prefix is long enough for the covering argument.
Indeed its $f$ product is at least $x/(32\cdot 2^{b+2})\ge t$, so
it has at least $\log_{32}t$ tiles, whereas $D=O(\log\log p)$.

Each possible $U$ is an affine function of $d_{\rm before}$ with
slope at most $400$ for $m\le1$. Hence all candidates in $[48,52]$
are covered by $O(\log p\cdot\rho^{-s})$ intervals of length at most
$400\rho$ determined by the prescribed bits alone. Enlarge each by
$3\rho$ at both ends. Their total length is
$O(\log p\cdot\rho^{1-s})=O(c^{1-s})<1$ for small $c$. Choose a
point in $[49,51]$ outside them and take an interval of length
$\rho$ on one side inside $[49,51]$. Every $j$ there stays at
distance at least $2\rho$ from every candidate $U$.

Set $j=(x-h_0)/t$ in that interval. Its real preimage in $t$ has
length $\asymp \rho p^\epsilon$ by the bracket endpoint formula.
This still admits the translated interval of length
$W=p^{\epsilon/2}$. All earlier odd prescriptions are compatible
with the fixed low bits. The new progression has
$\gg W/(q(\log p)^{O(1)})$ candidates, exceeding the translated
exceptional set after the same small choice of $\lambda$ with
strict exponent slack. The two original sieves and both signs
therefore survive.

Finally
$$
 \frac{N-p}{At}
   =j-U(1+108G_0/(128t))+O(ng/t)+\frac{\beta(g-G)}{At}.
$$
Both additive errors are $o(\rho)$ uniformly by the product bound,
and $G_0/t=o(\rho)$. For bounded $U$ this proves (2) by separation,
while $U>52$ already forces a fixed separation for large $p$.
Thus allowing an unbounded number of distant product classes cannot
fill these particular gaps.


### A separate exact count using the odd part

For any fixed positive $x=2^\nu z$ with $z$ odd, the number of
possible scaled lower heights across all products and sizes is
$$
                   O((1+\nu)z^{\log_2\theta}),
 \qquad \theta^3=\theta+1,\quad\theta>1,\quad
                    \log_2\theta<0.406.
$$
More precisely, the heights belong to $O(z^{\log_2\theta})$
geometric progressions translated by $(A+C)x$, plus that many
singletons. The bound counts distinct integers, regardless of word
multiplicity.

Cut the word just after its final active tile to obtain $V$ and
an inactive suffix $B$. Then $P_V=2^a z$ with $0\le a\le4$ and
$f_V\le (32/5) P_V$. A tile shape sequence of binary length
$L=\log_2 f_V$ determines all the masks uniquely, if they exist.
Indeed its product $g_V$ is known, so the initial reverse state
$P_V/g_V$ is known, and each given tile type has distinct digits.
There are $O(\theta^L)$ shape sequences by the recurrence
$F_L=F_{L-1}+F_{L-5}$ for parts 1 and 5, since
$\theta^5-\theta^4-1=(\theta^3-\theta-1)(\theta^2-\theta+1)$.
Summing up to $\log_2((32/5)16z)$ gives the asserted number of
prefixes with no extra logarithm.

For a nonempty $B$, one has $Q_B=f_B-g_B$, $S_B=0$ and
$h_B=T_B=g_B=5^m$. The ordinal product rule gives exactly
$$
 N=(A+C)x+5^m\big[A(h_V+S_V-P_V)+\beta g_V\big],
 \qquad 0\le5m\le\nu-a .
$$
The order of the inactive tiles is invisible here. An empty suffix
gives only one value per prefix. In the bracket region $48\le U\le52$
the restriction $m\le1$ even removes the factor $1+\nu$.

## Almost all strong modules through size five

**PROVED with a finite classification.** We can allow the ordinary
word to be **any** tournament with strongly connected components of
order at most five, except that the number of components of type
$(g,f)=(11,100)$ must be bounded by any fixed constant. All contacts
remain arbitrary on those vertices. The same construction gives
$$
                     |N-p|\gg At/(\log p)^{100/41}.              \tag{3}
$$
Here the fixed two-apex exterior and terminal are unchanged. The
constant may depend on the allowed number of exceptional components.
In particular no bound on the number of components of orders one,
three or four need be imposed. The clean $At$ separation at $G$ above
is used only for words on the original two tiles.

The condensation of a tournament is a total order. The component
profiles, counting isomorphism types, are as follows.

| size | $(g,f)$ |
|---:|---|
| 1 | $(1,2)$ |
| 3 | $(3,12)$ |
| 4 | $(5,32)$ |
| 5 | $(9,84)$ twice, $(11,100)$, $(13,104)$, $(15,108)$, $(15,120)$ |

The finite check covers every labelled tournament through size five
by the permutation orbits of strong representatives and the remaining
nonstrong labelled graphs. The ordinary four has just the sixteen
contact readings already used.

### A divisor limits the number of exceptional tiles

If an odd prime $\ell$ divides both $g'$ and $f'$ on $r$ tiles, then
$r\le1+v_\ell(x)$. Indeed in
$$
                  x=\sum_i\left(\prod_{j<i}g_j\right)
                    u_i\left(\prod_{j>i}f_j\right)
$$
every summand contains at least $r-1$ such factors. Lift the original
prescription $x\equiv0\bmod 18369\cdot13783$ to have $v_3(x)=2$ and
$v_{13}(x)=1$, by taking a nonzero next digit in each case. These
fixed odd lifts are compatible with $q,A,5$ and the low binary bits.
Thus there are at most three components from the types
$(3,12),(9,84),(15,108),(15,120)$ together and at most two from
$(13,104)$. With the hypothesized bound on $(11,100)$ we have a
constant budget $J$ for all tiles other than the singleton and four.
This is the only use of the classification in the interval argument.

### A bounded number of arbitrary exceptional tiles

The following proof works for **any** fixed finite extra menu of
strong tournament tiles with at most $J$ occurrences. Each $g'$ is
odd, as for all tournaments. Alternatively for this application,
oddness follows directly from the table. The active first tile still
gives $f=O(x)$ with a menu-dependent constant. Thus
$g=O(x^{\log_{32}5})$, since the extra tiles contribute a bounded
factor. There are $O(\log p)$ possible products $g$.
We need not assume $S=0$. Its contribution $\beta S/(At)$ to
the last estimate is negligible since $S\le g$.

The last active digit might be divisible by the entire two-part of
its tile's $f'$. Instead consider only candidates $48\le U\le52$.
At the last active tile the new $d$ is bounded below by a positive
constant depending on the finite menu. Indeed $f'-g'-v$ counts
splits with first path ending in a contact, including one with first
path that singleton. For the inactive suffix $B$ put
$f_B=2^l w$ with $w$ odd. We have $l\le b+2$ by $f_B\mid x$,
and $w=O(1)$ because only exceptional tiles contribute to it. Now
$$
       U=2^{b+7-l}(g_B/w)d_{\rm after\ active}
$$
implies $l=b+O(1)$ and $g_B=O(1)$. There are only a bounded number
of possible triples $(l-b,w,g_B)$. For each such choice, last active
tile and total $g$, the preceding state is
$$
             R_{\rm before}
     =\frac{g' g_B\,2^{b+2-l}(32t+27G_0)/(wg)-u}{f'} .
$$
Its corresponding prefix has $f\gg t$ and again has more than
$D$ tiles. Because the exceptional budget is fixed, prescribing
$5D+O(1)$ low bits of $t$ suffices for the reverse tree. Each extra
tile costs at most a fixed number of bits, namely $v_2(f')$. The
formula for $U$ has bounded slope in the preceding real variable.

For completeness take $\sigma=59/100$ and
$a=2^{-\sigma}+(5/32)^\sigma<1$. Put
$L=\sum (g'/f')^\sigma$ over all exceptional tile and mask choices.
Choose $B_0=1$ and $B_j=\max(1,LB_{j-1}/(1-a))$.
Weight an interval $I$ with $j$ exceptions left by
$B_j|I|^\sigma$. The two ordinary branches use at most a fraction
$a$ of this weight. All exceptional branches together use at most
the remainder. Thus the stopping argument gives $O(\rho^{-\sigma})$
intervals per candidate. Take
$D=\lceil\log_2(1/\rho)\rceil+J$, since every ordinary step at
least halves the length, and each exceptional step has contraction
at most one. A stopped length is bounded below by a fixed positive
multiple of $\rho$ since the menu is finite.
Choosing $\rho=c(\log p)^{-100/41}$ proves (3) exactly as before.

At this stage repeated unrestricted $(11,100)$ components evade the
shared-divisor bound. Nor does this exclude changing $x$ or the
terminal. A successful repair using only strong components through
size five at these selected gaps must use more copies of the
$(11,100)$ type than the preassigned allowance.

## All components through order five

**PROVED with finite classification.** A second prime removes the
last exceptional restriction. In the same two-apex construction, for
the same scaled lower terminal, one may select the bracket parameters
so that at its $x$ **every** strong host whose ordinary word has
strongly connected components of order at most five satisfies
$$
                  |N-p|\gg At/(\log p)^{200/41}.                  \tag{4}
$$
There is no bound on any of the tile counts. The stronger separations
for the original two-tile class hold simultaneously by avoiding the
union of the two real covers in the choice of $j$. All contact masks
are permitted. This concerns the specified gap, with the ordinary
vertex before the terminal still fixed as in the bracket.

### The prime five separates the two nontrivial alphabets

Use the preceding component table, valuation argument, and the lifts
$v_3(x)=2$, $v_{13}(x)=1$. At most five components fall outside
the three types singleton, ordinary four and $(11,100)$. Call the
last type $F$. Since $x$ is a unit at five, **no tile with $5\mid g'$
can precede any $F$**. In the expansion for $P$ every term up to
and including the earlier tile would contain the later $f'=100$.
Every term after that tile would contain the earlier $g'$. In
particular all $F$ tiles precede all fours, with singletons allowed
between them. The full product $g$ has $O((\log p)^2)$ possibilities.

The $F$ representative has adjacency rows $(16,17,3,7,12)$ in
bit notation. The 32 contact masks have distinct digits $u$ in
$[0,100)$. At an $F$ step the remaining product $g_{\rm current}$
is prime to five, because there could be no earlier tile with
$5\mid g'$. Thus $11R_{\rm current}\bmod100$ selects **at most
one** $F$ digit. This uses both primes 2 and 5. Binary data alone
would allow several digits.

### Precision and the size of the error

Split just after the last active tile, writing $V$ for the whole
prefix including it and $B$ for the inactive suffix. We have
$f_B\mid x$, so $B$ contains no $F$. Write $f_B=2^l w$ with $w$
odd. Then $l\le b+2$ and $w=O(1)$ by the exceptional budget.
Consequently $f_V\ge x/f_B\gg t$. The first tile is active, so
$P_V\asymp f_V$. The last active tile gives $d_V\gg1$ by the
split ending in a contact. Uniformly
$$
 g_V\ll f_V^{0.53},\qquad
 xd=P_Vg_Bd_V\gg f_Vg_B,\qquad
 \frac{ng}{xd}\ll(\log p)t^{-0.47}.
$$
Here $\log_{100}11<0.53$. This relative estimate matters for small
$\epsilon$, as bounding $g$ by $O(p^{0.53})$ alone would not suffice.
It gives
$$
 \frac{N-p}{At}=j-U\big(1+O(G_0/t+(\log p)t^{-0.47})\big)+O(G/t)
$$
even allowing $S\ne0$, since $S\le g$. Thus only $U\in[48,52]$
needs the real cover. Again $U=2^{b+7-l}g_Bd_V/w$ implies
$l=b+O(1)$ and $g_B=O(1)$. For each $g$ there are only constantly
many triples $(l-b,w,g_B)$ to consider.

Start the reverse tree at $V$, with state $R_V=x/(f_B g_V)$.
For each product and suffix triple this state is determined to
the needed precision by fixing $5D+O(1)$ binary and $2D+O(1)$
base-five digits of $t$. To see the latter assertion, after any
further stripped suffix $Y$ of $V$, two values of $t$ with the
same chosen reverse steps give states differing by
$$
              \frac{\Delta x}{f_B f_Y g_{\rm current}}.
$$
This follows by iterating the inverse rule for $R$. At a possible
$F$ step $g_{\rm current}$ is a unit at five and $f_B$ is too.
The exponent $v_5(f_Y)$ is at most $2D+O(1)$ by the bounded number
of exceptional tiles. This proves sufficiency of the 5-adic
digits, increasing the fixed additive constant by two if necessary.
The binary assertion follows the same way from
$v_2(\Delta x)=b+7+v_2(\Delta t)$ and $l\le b+2$.
Choose the low base-five digits by lifting the existing prescription
$x\equiv1\bmod5$, possible because the slope in $t$ is a power of
two. These extra bits still cost only a polylogarithmic factor.

### A single change of ordinary alphabet

Put $\sigma=59/100$, $a=2^{-\sigma}+(5/32)^\sigma<1$ and
$e=(11/100)^\sigma$. In reverse order, before the first $F$
there are ordinary branches singleton and four. The first $F$
moves to a second phase where only singleton and $F$ remain.
Exceptional tiles may be overcounted in both phases. Charge a
length $u$ the weight $Hu^\sigma$ in the first phase and $u^\sigma$
in the second, with $H\ge1$ so large that $a+e/H<1$. The second
phase has ordinary weight ratio at most $2^{-\sigma}+e<1$.
The exceptional budget is absorbed by multiplying both weights
by the same $B_j$ of the previous argument, replacing $a$ there
by $\max(a+e/H,2^{-\sigma}+e)$. Thus the stopped interval count
is still $O(\rho^{-\sigma})$ per product and suffix triple.

The total length after enlargement is
$O((\log p)^2\rho^{1-\sigma})$. Taking
$\rho=c(\log p)^{-200/41}$ with small $c$ proves (4). Both
the single-phase original cover and this one can occupy less
than a quarter of $[49,51]$ each after enlargement. Use a
subinterval of the smaller length around a point left over, and
prescribe enough digits for both. Nothing else in the two sieves
changes. This excludes recursion through all these ordinary modules
at the chosen gaps. It does not give an exclusion at every gap or
when larger strongly connected components are unrestricted.

## Reproduction

Run `python3 -B 04-computation/experiments/chan_pak_placement_hole.py`
for the local reverse branches, multiplicative orders and third placements.
Run `python3 -B 04-computation/experiments/chan_pak_small_modules.py`
for the full strong component table, the digits of $F$, and rational
bounds for the contraction estimates. The [recursive construction](chan-pak-recursive-interval.md)
chooses different low digits to enter the older interval many times.
