# Five pairs realize the full lattice of lower-endpoint motion at fixed gap

**PROVED with ten finite seeds.** Keep the same exterior and change
only the homogeneous terminal. For any exterior reading the first
three slot counts, five pairs of order-nine terminals preserving the
gap $240c_3$ realize the **whole difference subgroup** available from
any substitutions within a common odd order. This concerns the integer span.
We also exhibit actual parallel shifts of $+2$ at gap 480, of $+192$
at infinitely many gaps, a family of exact collisions, and four
simultaneously prime corners.

Here $P(z)$ counts ordered path covers in $z$ slots allowing empties.
Write $(h,k,t)=(P(1),P(2),P(3))$ and
$c=(c_1,c_2,c_3)$ for the exterior coefficient row. The
[quintic-gap theorem](chan-pak-quintic-gaps.md) controls the difference
of two heights while fixing $h,k$. To move the *position* as well, take
a second pair, allowing $h,k$ and the common third reading to change.

## 1. The full integral span

Use these lower triples, each paired with $(h,k,t+240)$. Both members
of each pair are strong nine-vertex tournaments.

| pair | $h$ | $k$ | $t$ |
|---|---:|---:|---:|
| A |1969|32996|282339|
| B |1993|33068|282267|
| C |2601|41076|336219|
| D |2627|41140|336105|
| E |637|14696|154599|

The [checker](../04-computation/experiments/chan_pak_five_terminal_motion.py)
gives all ten binary orientations and subset counts.

For odd orders, any two slot polynomials differ by an odd polynomial.
At a fixed order its coefficients are even by the
[ordered-partition parity argument](chan-pak-golden-quintic-twins.md).
For different odd orders evenness need not hold, so throughout the
lattice statement each comparison is **within a common order**.
The order may differ between comparisons. Reduce the difference after
division by two modulo the monic polynomial
$z(z^2-1)(z^2-4)(z^2-9)$. The remainder is integral and odd.
Thus every change in the three readings belongs to
$$
 \Lambda=\langle (2,4,6),(2,16,54),(2,64,486)\rangle_{\mathbb Z}.
$$
The determinant is 5760. Relative to A, the four differences from
B, C, D, E have maximal minors
$$
       13397760,\quad -404052480,\quad -372147840,\quad 534303360.
$$
Their gcd is 5760, so these differences generate $\Lambda$ by the
integer index formula. This is optimal at the level of the subgroup
even though *all five* lower triples have upper partners at the
same minimal third-reading gap. Appending a singleton multiplies
each slot polynomial by $z$. Thus the even-order analogue at gap
$720c_3$ realizes $\operatorname{diag}(1,2,3)\Lambda$, the full even
difference lattice by the same reduction after removing $z$.

In particular the exact gcd of all resulting lower endpoint differences
at the odd gap is
$$
 g(c)=2\gcd(c_1+2c_2+3c_3,\ c_1+8c_2+27c_3,\ c_1+32c_2+243c_3).
$$
This formula also holds for a rescaled row after ordinally appending
the same three-slot multiplier to every terminal. A gcd does not give
an individual pair with that motion.

## 2. The only extra prime in a last-win row is five

Use [the last-win construction, section 1](chan-pak-last-win.md#1-three-heights-around-a-common-value)
with reversed apex edge and final bit $b=1$. Equivalently, with the
ordinary edge, use the bits of $x\ge1$ as letters $0,1$, then letter
3. Write $a=x\bmod 2$ and use
$$
 R(0)=0,\qquad R(2q+j)=R(q)+j(q+(q\bmod 2)).
$$
The exterior row is
$$
 (S,T,U)=(-1-R-3x-a,\ 3-R+3x,\ 2x).
$$
Now $g(c)=2\cdot5^\nu$, with
$$
 \begin{aligned}
 \nu\ge1 &\iff x\equiv a-1,\quad R\equiv 2+a\pmod5,\\
 \nu=2 &\iff a=1,\quad x\equiv5,\quad R\equiv8\pmod{25}.
 \end{aligned}
$$
Examples $x=1,24,555$ give $2,10,50$ respectively.

Indeed $S+2T+3U=5-3R+9x-a$ is odd since $R$ is even. It is nonzero
modulo three. The three rows after division by two have determinant
720, so a prime above five in the gcd must divide $S,T,U$, impossible
because $S-T+3U=-4-a$. Modulo five the three equations reduce to
$S=0,T=U$, giving the first criterion. A factor $5^j$ in the reduced
gcd forces $5^{j-1}\mid S,T,U$ by the adjugate and $v_5(720)=1$.
Thus $j\le2$. At $j=2$ one must have $a=1$. On dividing the row by
five the same conditions give $2(U/5)\equiv-1\pmod5$, whence
$x\equiv5$ and $R\equiv8$ modulo 25. These imply the divided
conditions as well.

Consequently the frequencies of $2,10,50$ among all $n$-bit addresses
tend respectively to $24/25,49/1250,1/1250$ with exponentially small
errors in $n$. At each parity $(x,R)$ is uniform to that accuracy
modulo 25 by the [carry estimate](chan-pak-carry-sieve.md#1-a-digit-estimate-uniform-in-all-the-exterior-bits)
with the final bit fixed. There is one cell modulo five at each
parity and one cell modulo 25 at odd parity only.

## 3. Actual motion in the two directions

The A and B pairs on this **one exterior** give exactly the four counts
$$
   H_{ij}=97019+657759x-34965R-1969a
            +i(192-96R-24a)+480xj,\qquad i,j\in\{0,1\}.
$$
The vertical gap reads $x$ directly. The horizontal shift reads
the nonlinear carry $R$ directly after $a$ is known. In particular
the slope of $x$ cancels entirely in the horizontal direction.

* For $x=2^m y$, $m\ge1$, the shift is the constant $192-96R(y)$.
  The horizontal shift is $+192$ for $y=1$ and zero for $y=3$.
  In the latter case two different terminal triples coincide at
  both ends of the prescribed gap.
* At the prime address $347$ all four numbers are prime. The rows are
  $(218057713,218224273)$ and $(218029657,218196217)$.
* For the **forward** edge with $x=1,b=0$, the coefficient row is
  $(-1,4,2)$. The C and D pairs give
  $(834141,834621)$ and $(834143,834623)$. This realizes two actual
  simultaneous $+2$ shifts at unchanged gap 480. There is no claim of
  a uniform $+2$ at each prescribed gap.

All hosts are strong by the first-site and last-site paths of the
last-win construction. The four affine forms in the displayed formula
also admit the simultaneous sieve of
[quintic gaps, section 4](chan-pak-quintic-gaps.md#4-a-simultaneous-sieve-in-two-languages).
For odd $n$-bit addresses (odd as integers), take the odd radical
of $15\cdot34965\cdot35061$ and freeze $(x,R)$ at the residue of
347. All four forms and the address are units there by the finite
test. At every other prime the cost coefficients are units, so
the five lines including $x=0$ cover at most $5\ell$ points modulo
$\ell$. The same carry estimate, level and dimension-five sieve give
$\gg 2^n/n^5$ distinct addresses with all five numbers free of prime
factors through $2^{\eta n}$ for some $\eta>0$. This counts rectangles
of integers, not prescribed primes.

## 4. Why inserting an arbitrary chain does not preserve a 240 difference

Fix two marked terminal templates of the same order, and replace
the marked vertex in each by a homogeneous transitive chain of length
$m\ge1$. Each fixed slot reading is a finite sum of terms $d_j j^m$
for positive integers $j$. Indeed, contract the maximal chain visits
inside each slot. The contracted patterns are finite in number for
fixed exterior and slot count. A pattern with $r$ visits uses the
ordered nonempty $r$-slot count of the chain, a sum of such powers
by inclusion-exclusion. Any fixed linear identity among these readings
holding for infinitely many $m$ therefore holds for every $m$, since
the largest surviving base otherwise dominates. In particular equal
first and second readings and a third difference 240 cannot persist
on an infinite subsequence. Some $m$ makes the terminal order even,
where the third difference must be divisible by 720.

**Reproduction.** Run
`python3 -B 04-computation/experiments/chan_pak_five_terminal_motion.py`.
It checks the ten boards and minors, the formula and gcd cases through
1024, direct adjacency counts at small addresses, and the prime
rectangle by trial division.
