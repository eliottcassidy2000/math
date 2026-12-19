# A 13-hit cycle transforms into one cycle or five

**PROVED with finite inputs.** Use the [two 13-hit pairs](fermat-two-thirteens.md).
At $F_5$ the binary additive Fourier transform of a single unit
cycle indicator is a single unit cycle indicator. At $F_6$ it
is the sum of **five** distinct unit cycle indicators. This
holds for every primitive-root orientation, including for each
of the 13-hit cycles.

Among binary observers supported on units, constant on the
tripling and doubling cycles, fixed by Fourier transform and
pairing oddly with the combined marks, the least number of
cycles in the support is
$$
                 1\quad(F_5),\qquad 3\quad(F_6),
$$
allowing the orientation to vary. Thus the equal counts 13
have different Fourier behavior even after moving the origin.

## The two coordinates

Write $P=F_n=pq$ with the following $q$, and use the
[certified orders and cycle counts](fermat-two-thirteens.md#the-labels-on-the-odd-pair).
For $x$ a unit put
$$
       x^{(q-1)/d}=\omega^{j(x)},\qquad
       x^{(q-1)/2}=(-1)^{s(x)}\pmod q.
$$
Here $j(x)\in\mathbb Z/d$ and $s(x)\in\mathbb F_2$. These two
coordinates are precisely the square and the $d$th power of the
order-$2d$ cycle label in that calculation. Denote the indicator
of cycle $(j,s)$ by $I_{j,s}$ and $B_j=I_{j,0}+I_{j,1}$.

| $n$ | $q$ | $d$ | $\omega$ | Combined mark count per cycle at phases $0,1,\ldots,d-1$ |
|---:|---:|---:|---:|---|
| 5 | 6700417 | 3 | 660974 | 13, 8, 8 |
| 6 | 274177 | 7 | 2009 | 14, 13, 6, 10, 6, 4, 8 |

Use the [binary Fourier transform](fermat-marked-subtrace.md)
$\widehat f(a)=\sum_{x\bmod P} f(x)\zeta^{ax}$ with a primitive
$P$th root in characteristic two. By CRT, the unused $p$-component
contributes one at every nonzero frequency modulo $p$ and zero
at zero. On the $q$-component each cycle has even fiber size
$(q-1)/(2d)$, so the transform vanishes at zero there too.
Only the unit frequencies remain. Write $\xi$ for the induced
primitive $q$th root, which ranges over all such roots as
$\zeta$ varies.

## Why the prime 3 and the prime 7 give different spreads

Over $\mathbb F_q^\times$ let $C_j=\{x:j(x)=j\}$ and put
$$
 G_j=\sum_{x\in C_j}\xi^x,\qquad
 H_j=\sum_{x\in C_j}s(x)\xi^x,\qquad T=\sum_j H_j .
$$
All are binary since doubling preserves both coordinates. The
cyclic word $G$ has exactly one nonzero entry. Indeed the
transform on words constant on the $C_j$ is convolution with
$G$ after reversal. It squares to the identity because $-1$
preserves all phases. Hence $G$ has odd weight and has even
intersection with each of its nonzero translates. Weights
3 and 7 are impossible since the number of unordered pairs
would be odd, whereas pairing the two opposite differences
shows that count is even. At length seven, weight five also
fails. The complement has two points, and a translate disjoint
from those two gives an intersection of size three for $G$.

Define
$$
 \delta_j=\sum_{x\in C_j,\ x\ne1}s(1-x)
   =\begin{cases}
       s((q-1)/d)&j=0,\\
       s(1-\omega^j)&j\ne0 .
     \end{cases}
$$
The second equality follows by evaluating $X^{(q-1)/d}-\omega^j$
at one, using the derivative at a root. The key identity is
$$
                     T G_j=H_j+\sum_i G_i\delta_{j-i}.
$$
In the product on the left, group $(x,y)$ by $z=x+y$, with
$x\in C_j$, $y\ne0$ and weight $s(y)$. The zero sum gives
zero because $(q-1)/(2d)$ is even. For $z\in C_i$ write
$u=x/z\in C_{j-i}$ and exclude $u=1$. Now
$s(y)=s(z)+s(1-u)$. The number of allowed $u$ is odd exactly
when $j=i$, giving the formula.

Scaling $\xi$ by a unit in the exponent can simultaneously
put $G$ at phase zero and set $T=0$, since the two coordinates
are independent. In this orientation $H=\delta$. A direct
quadratic residue test gives
$$
       \{j:\delta_j=1\}=\varnothing\quad(n=5),\qquad
                          \{3,-3\}\quad(n=6).
$$
For a frequency with coordinates $(i,t)$ the transform of
$I_{j,s}$ reads the period for $(j+i,s+t)$. The two period
words for signs 1 and 0 are $H$ and $G+H$, respectively.
Restoring all orientations, we obtain, with $c\in\mathbb Z/d$
and $b\in\mathbb F_2$ arbitrary,
$$
        \boxed{\widehat I_{j,s}= I_{c-j,b+s}
                       +\sum_{u:\delta_u=1} B_{c-j+u}.}
$$
In particular $\widehat B_j=B_{c-j}$ at both sizes.

## Fewest cycles in a fixed witness

At $F_5$ choose $c=b=0$ to fix either 13-hit indicator. At
$F_6$ center the reflection at phase one by $c=2,b=0$. Then
$I_{1,s}+B_4$ is fixed, since the two additional pairs in
$\widehat I_{1,s}$ are $B_4$ and $B_{-2}$ and these pairs
interchange. Its mark pairing is odd.

A singleton cannot be fixed at $F_6$. Two cycles over the same
phase have even mark pairing. For a fixed sum of two singletons
over different phases, reducing the formula to the parity per
phase shows the reflection must interchange them, since it has
only one fixed phase. Let the two phases be $i,j$. The extra
pairs lie at $i\pm3,j\pm3$. At least one pair occurs just once
outside $\{i,j\}$. Indeed if $j-i\ne\pm3$, the two translated
two-point sets are distinct and both miss $\{i,j\}$. If
$j=i+3$ the two outside points $i-3,j+3$ are distinct modulo
seven, and the other case is symmetric. This rules out support
two and proves the minimum.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_thirteen_fourier.py`.
The [checker](../04-computation/experiments/fermat_thirteen_fourier.py)
evaluates the mark and residue tests and then checks every
binary cycle observer in all $2d$ orientations of the formula.
The numbers of attaining oriented observers are two and four
respectively. This uses the displayed finite prime data and
does not assert that any future index has a 13-hit cycle.
