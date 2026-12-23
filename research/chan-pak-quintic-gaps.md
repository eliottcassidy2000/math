# Every allowed difference for a block with two protected readings

**PROVED, with finite certificates.** Replace a homogeneous block in a
tournament by another of the same positive order, keeping its two
ordinary slot readings $P(1),P(2)$, and keep the entire exterior fixed.
Over all such pairs the exact set of changes of the Hamilton count is
$$
 \begin{array}{c|c|c}
 \text{block order}&\text{changes}&\text{one fixed pair attaining all}\\\hline
 \text{odd}&480\mathbb Z&9\text{ vertices}\\
 \text{even}&1440\mathbb Z&10\text{ vertices}.
 \end{array}
$$
The union is over orders of the indicated parity. Both hosts can be
strong, of the same order, on $\log_2(2+|x|)+O(1)$ vertices with both
heights $O(1+|x|)$ for multiplier $x$. There is a second realization
with both counts and their sevenfold multiples on the same address,
where the common gap unit is rescaled by a fixed third slot count.

**FINITE-EXACT.** One input with no adjacent ones gives four prime
Hamilton counts, two of them 173-digit primes with both sevenfold
partners. **PROVED.** A positive power of the height can be used as
the simultaneous small-prime cutoff for exponentially many such words.
The primality statement is finite. **OPEN.** No coverage of prescribed
prime heights follows from coverage of differences.

This uses the [last-win family, §1](chan-pak-last-win.md#1-three-heights-around-a-common-value)
for the exterior, the [matching criterion](chan-pak-exterior-questions.md#an-intrinsic-exterior-question)
for visits and the [fifth trace](chan-pak-golden-quintic-twins.md)
for the block. The earlier [four-count projection](chan-pak-six-carry-interval.md)
allows two moving rows. Here fixing one row makes two actual counts
suffice. The restriction to a substitution preserving both slots is
essential. Unrestricted one-edge changes already give all even integers.

## 1. The quintic is the primitive odd difference

Put $D_5(z)=z^5-5z^3+5z$ and
$$
      F(z)=2(D_5(z)-z)=2z(z^2-1)(z^2-4)
          =240\binom{z+2}5 .
$$
By the slot parity and coefficient argument in the
[ten-vertex construction](chan-pak-golden-quintic-twins.md#a-two-slot-collision-with-sharp-third-reading),
every difference of the specified kind is divisible in $\mathbb Z[z]$
by $F$ at odd orders and by $zF$ at even orders. Indeed after dividing
out the coefficient factor two, the roots include $0,\pm1,\pm2$,
with a double zero at even orders. At every integer $z\ge0$ the
values of $F$ are divisible by 240, and those of $zF$ by 720 since
$$
       z\binom{z+2}5=3\binom{z+2}5+6\binom{z+2}6 .
$$
The same divisibilities hold for the coefficients in the binomial
basis by finite differences. These coefficients count ordered covers
by nonempty paths. The differences start at depth three, and every
such coefficient is multiplied by a multiple of $(j-1)!$ at depth
$j$ in an ordinary host. Indeed the $j-1$ exterior excursions may be
permuted freely between the block runs, each starting at an out-neighbor
and ending at an in-neighbor of the block. This gives the extra two.

For sharpness the ten-vertex pair has difference $zF(z)$. Here are
two **strong** nine-vertex blocks $E_0,E_1$ with difference exactly
$F(z)$, encoded by the upper triangle in row order, 1 for a forward arc.

| block | code | $P(1)$ | $P(2)$ | $P(3)$ |
|---|---|---:|---:|---:|
| $E_0$ | 101011111110101110111110111101111110 |809|17560|177435|
| $E_1$ | 110111111111101111101100111111110101 |809|17560|177675|

The script below checks the polynomial at zero implicitly and at each
of $1,\ldots,9$ by subset recursion. In particular this is the actual
odd polynomial associated to the double golden root of
$D_5(z)+2=(z+2)(z^2-z-1)^2$. There is no factor $z$ left over.

## 2. A prescribed multiplier from one binary row

For $x\ge1$ take the first row of apex wins to be the binary expansion
of $x$ followed by 0 and the second row to have just its last bit set.
Orient the edge from the first apex to the second. All chain sites
beat the terminal, which beats both apices. The first site reaches all
later sites and the terminal, which returns to the first via the first
apex. The second apex reaches the last site. Thus every host is strong.

Write $a=x\bmod2$ and
$$
 R(0)=0,\qquad R(2q+i)=R(q)+i(q+(q\bmod2)) .
$$
By the [last-win formula](chan-pak-last-win.md#1-three-heights-around-a-common-value)
the coefficient row on $(P(1),P(2),P(3))$ of the terminal is
$$
             c=(1-R(x)-x-a,\ 2-R(x)+2x,\ 2x).                  \tag{1}
$$
The third entry can be seen without the full calculation. To have
three terminal runs both apices must follow runs, with the last
run ending the path. The second apex has to start a gap with the last
chain vertex. If the other starts its gap at site $i$ then its bit
must be one. Earlier sites go before the first run. Each later site
apart from the last can go there or in the gap starting at $i$.
With $m$ bits these give $2^{m-i}$ choices, for either order of the
apices. Summing gives $2x$. No four visits are possible.
Consequently changing the terminal gives $480x$ or $1440x$ exactly.
Reverse the substitution for negative changes. For zero one may use
the blocks with just one possible excursion in a directed triangle.
The bound $0\le R(x)\le x$ follows by induction, giving linear heights.

## 3. Which twins survive the sevenfold multiplication?

Write $(h,k,z)$ for the three slot readings of the lower order-275
block $B$ of the [sevenfold splice](chan-pak-spliced-independent-apices.md#the-certificate).
The upper block $C$ has triple $7(h,k,z)$. Append either one after
$E_j$ **inside** the terminal. The full count is the contraction
$$
             c\cdot \operatorname{diag}(h,k,z)P(E_j)
$$
where $P(E_j)$ here is the column of three readings. The gap after
appending $B$ is $480zx$. Replacing $B$ by $C$ multiplies both
answers by seven. This is a simultaneous transfer with no change to
the chain, apices or nine-vertex blocks.

A primitive slot vector need not stay primitive under this coordinate
product. For the ten-vertex lower block the three products have gcd
5. For the earlier [order-nine pair's lower block](chan-pak-four-switch-fiber.md#1-which-count-is-moving)
the gcd is 68799. For the two new blocks
$$
                       \gcd(809h+17560k,480z)=1.
$$
This last test makes the two scaled answers an invertible affine
function of $(R,x)$ modulo every prime away from its determinant on
each parity class. In fact the absolute determinant is
$(809h+17560k)\cdot480z$. Over the integers their difference gives
$x$ first, then either value gives $R$.

In the table, $p_0,p_1$ use $E_0,E_1$ alone and $q_0,q_1$ additionally
use $B$. All four entries in each row are certified primes. The same
word gives $7q_0,7q_1$ using $C$.

| $x$ | $p_0$ | $p_1$ | digits of each $q_j$ | $c$ |
|---:|---:|---:|---:|---|
| 86381 | 32486532371 | 32527995251 | 170 | $(-147971,111174,172762)$ |
| 339757397 | 128068802790767 | 128231886341327 | 173 | $(-566134487,453137706,679514794)$ |

The first address is prime. The second has no adjacent ones in either
row. Another example uses the reversed apex edge at $x=21649$, with
coefficient row $(-54893,75001,43298)$. Both scaled answers are
169-digit primes. The address is also prime.

## 4. A simultaneous sieve in two languages

**PROVED.** For some absolute $\eta>0$ and every sufficiently large
bit length $n$, the following numbers of odd $n$-bit addresses give
$p_0,p_1,q_0,q_1$ all free of prime factors through $2^{\eta n}$.

* At least $\gg 2^n/n^5$ unrestricted addresses, **also** with $x$
  free of these factors.
* At least $\gg \varphi^n/n^4$ addresses with no adjacent ones,
  $\varphi=(1+\sqrt5)/2$, with no roughness requirement on $x$.

These count distinct pairs in either projection since the difference
recovers the address. All four heights are $\asymp 2^n$ by (1),
$R(x)\le x$ and the displayed triples. The large constants are fixed.

For odd $x$ the four forms in the variables $(x,R)$ have the shape
$$
        -(\alpha+\beta)R+(-\alpha+2\beta+2\gamma)x+2\beta ,
$$
with $(\alpha,\beta,\gamma)$ the unscaled or scaled terminal triple.
All heights are odd. Put $Q$ equal to the odd radical of
$15(809+17560)(809h+17560k)$. Freeze $(x,R)$ modulo $Q$ to its
value at 86381. All four heights and that address are units by
the finite certificate.

For unrestricted addresses use the [carry estimate, §1](chan-pak-carry-sieve.md#1-a-digit-estimate-uniform-in-all-the-exterior-bits).
Its cost is $f(x)=x-(x\bmod2)-R(x)$ by the bit-pair formula.
Fix the high and low bits to one. For odd $d\le 2^{\delta n}$ the
probability at each pair of residues of $(x,R)$ is
$d^{-2}+O(2^{-cn})$ for some $c,\delta>0$. Indeed a nonzero cost
frequency is covered with any address phase, and for the address
alone we count an interval in steps of two. For $\ell\nmid 2Q$ the
five forbidden lines cover at most $5\ell$ points of the plane mod
$\ell$. The excluded densities multiply by CRT. After imposing the
fixed tests, at squarefree $d$ outside $2Q$ the total error is
$O_Q(d^2 2^{-cn})$ by summing over cells. This is summable with
exponential saving to a small power of $2^n$.

For legal addresses use the subfamily $x=U+1$ where $U$ has the
binary form $10w00$ and $w$ is uniform among legal words of length
$n-4$. There are $\asymp\varphi^n$ choices. With $F$ now denoting the
address cost of the [twelve-count sieve, (1)](chan-pak-twelve-count-sieve.md#1-keeping-the-address-distribution-in-the-main-term),
$$
 R(U+1)=R(U)+U/2=3U/2-F(U).
$$
Here $F(U)=U-R(U)$ and $U/2$ is even. Thus given an address residue
of $U$ at an odd modulus, prescribing $R(x)$ specifies exactly one
cost residue. Retain the auxiliary condition $4\mid F(U)$. The cited
joint estimate gives the actual mass of each address residue times
$1/(2d)$, up to exponentially small absolute error, at modulus $d$.
The fixed address class mod $Q$ has positive mass by the separated
terminal bits of [that sieve](chan-pak-twelve-count-sieve.md), since
their equal unit increments can reach any prescribed class while
preserving legality. This proves positive mass of the frozen tests.

For each $\ell\nmid 2Q$ and each address residue, pad the at most
four forbidden cost residues to exactly four, as in the same sieve.
All cost coefficients are units there. At squarefree $d$ coprime to
$2Q$, every address compatible with the frozen tests has the same
number $4^{\omega(d)}$ of excluded cost choices simultaneously at all
primes dividing $d$. Summing the joint estimate at $Qd$ and normalizing
by the fixed mass gives density $\prod_{\ell\mid d}4/\ell$ with total
error $O_Q(d^2 2^{-c'n})$. This step keeps the actual address masses,
which need not be uniform at growing moduli.

Apply the [fundamental lemma of the sieve](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf)
as in [the carry sieve, §2](chan-pak-carry-sieve.md#2-sieving-the-complementary-block)
to these two level estimates. The local densities have dimension
at most five and four respectively by Mertens' product estimate.
Taking the cutoff a sufficiently small fixed power of the level yields
the stated bounds. No sieving assertion here selects a prescribed
prime. In particular the quintic gap fixes $x$ while the position
of the lower endpoint still involves the nonlinear cost $R(x)$.

**Reproduction.** Run
`python3 -B 04-computation/experiments/chan_pak_quintic_gaps.py`
with PARI/GP. The [checker](../04-computation/experiments/chan_pak_quintic_gaps.py)
uses the two explicit order-nine boards, checks the polynomial,
the coefficients through 256 and the actual adjacency path counts
of both unscaled boards through $x=4$. It checks the fixed products,
both lanes and GP's `isprime` on the specified prime examples.
