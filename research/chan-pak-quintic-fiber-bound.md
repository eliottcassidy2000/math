# How many lower endpoints can an exact quintic gap have?

**PROVED.** Keep the [two-apex splice](chan-pak-spliced-independent-apices.md#the-attachment-and-its-three-coordinates)
and the [quintic substitution](chan-pak-quintic-gaps.md#1-the-quintic-is-the-primitive-odd-difference).
For each integer $x>0$, over **all widths together** the number of
strong marked words with $c_3=2x$ is
$$
 O(x^\beta),\qquad
 \beta=\log_3 2+\frac1{2(2+\log_2 3)}=0.7704012\ldots .
$$
In particular fixing the difference $480x$ in the nine-vertex construction
leaves at most that many choices for the lower endpoint. For each fixed
pair of terminals the same conclusion applies when the difference
unit changes to any other fixed nonzero multiple, including the
sevenfold splice. There is a deterministic exact inverse enumerating
the whole fiber in
$$
                 O\big(x^{(4/3)\log_3 2}(\log(2+x))^{O(1)}\big)
$$
bit operations. The exponent is $0.84124\ldots$.

This bound holds for *each* specified positive third coordinate, even
when the first two coefficients are allowed to vary without restriction.
For a fixed finite menu of terminal pairs with common first two slots
within each pair, different third slots and orders at least three, insist on gap multipliers
from any one preselected list of $O(Y^\theta)$ positive integers.
If $\theta<1-\beta$, only $O(Y^{\theta+\beta})$ possible lower
endpoints up to $Y$ survive, including prime ones. Indeed the lower
Hamilton count is at least $c_3$ when the terminal has at least three
vertices. In the nonempty-slot basis $c_3$ counts actual three-run
patterns and every such terminal has a three-path cover. The
obstruction is to sparse lists of prescribed differences. An adaptive
multiplier varying freely with the answer escapes it.

## 1. An averaged bound with adversarial right-hand sides

For two binary strings of width $n$ set
$$
 B(u,v)=\sum_{i<j}2^{j-i-1}3^{n-j}(u_i v_j+v_i u_j),\qquad
 F(u)=\sum_{i=1}^n 2^{i-1}3^{n-i}u_i .
$$
Here $B=c_3/2$, an integer in $[0,3^n)$ since $B$ counts three-color
assignments with two specified nonempty colors passing the first-site
tests in one apex order. Also $0\le F(u)<3^n$. If $p,q$ have width
$k$ and $a,b$ width $s$, with $P,Q$ the high-bit-first binary values
of $p,q$, the crossing pairs give
$$
 B(pa,qb)=3^s B(p,q)+P F(b)+Q F(a)+B(a,b).
$$

For every fixed real $T\ge0$ and arbitrary targets $z_v$, one per
row $v$ with $v_1=1$, we claim
$$
 \sum_{v:v_1=1}\#\{u:B(u,v)+T F(u)=z_v\}
               \ll 2^{\lambda n},\qquad
 \lambda=1+\frac{\log_2 3}{2(2+\log_2 3)} .
                                                               \tag{1}
$$
The implied constant is independent of $T$. It is important that the
targets may depend on $v$.

**The front.** Fix $v$. Write $a_i$ for the coefficient of $u_i$.
Directly from the sum,
$$
 \frac{a_i}{2^{i-1}3^{n-i}}
   =T+\sum_{j<i}2^{-j}v_j+2^{-i}\sum_{j>i}(2/3)^{j-i}v_j .
$$
This differs from $T+\sum_j2^{-j}v_j\ge1/2$ by at most $2^{1-i}$.
For any split $n=k+s$ select positions $9,11,13,\ldots$ up through
$k-10$ in the first row $u$. Each selected coefficient is larger than
the sum of all later selected coefficients and **all** coefficients
in the last $s$ positions. Indeed the normalized factors from position
9 onwards are within relative error $1/64$ of a common value, and
$$
      \frac{65}{63}\left(\frac{4}{5}+3(2/3)^{11}\right)<1 .
$$
The first term sums every second subsequent position. Fix the
unselected bits in the first $k$ positions. A solution now forces
all selected bits by greedy subtraction before knowing any suffix
bits. There are $O(2^{k/2})$ settings to try.

**The back.** Write $v=qb$ as in the split and let $M_v$ be the
largest fiber on binary $a$ of the remaining map
$$
                a\longmapsto (Q+2^k T)F(a)+B(a,b).
$$
Assume $k\ge1$. Relative to one point in a largest fiber the other
$M_v-1$ points give distinct nonzero signed differences
$e\in\{-1,0,1\}^s$. By linearity they satisfy
$$
 (Q+2^kT)F(e)=-B(e,b),\qquad |F(e)|<2^{1-k}3^s.                 \tag{2}
$$
Indeed $Q\ge2^{k-1}$, and $B(e,b)$ is the difference of two readings
in $[0,3^s)$. The signed map $e\mapsto F(e)\bmod 3^s$ is bijective.
Reduce modulo three to recover the last digit, subtract and divide by
three, then repeat. Thus $F(e)\ne0$ and (2) allows at most
$4\cdot 3^s/2^k$ signed patterns. For each fixed $b,e$, equation
(2) determines **at most one** prefix integer $Q$. Consequently
$$
            \sum_{v:v_1=1} M_v\le 2^{n-1}+4\cdot 2^s3^s/2^k .
$$
This charges extra preimages to their signed difference, rather than
counting all pairs giving that difference. Multiply by the front
cost and take $k=\lceil n\log_2 3/(2+\log_2 3)\rceil$, ensuring
$3^s\le 2^{2k}$. This proves (1).

## 2. Remove the unknown width

For $x>0$ both rows are active. By the
[strength criterion](chan-pak-six-nim.md) a strong word has nonzero
first letter. Account for swapping the rows by a factor of at most
two, retaining both orders for the actual endpoint computation.

* If just one row starts with one, cut immediately before the first one
  of the other row. The prefix has binary values $P>0,0$ in the
  corresponding order, and the two suffixes $u,v$ have common width
  $n$ with $v_1=1$. Then $x=P F(v)+B(u,v)$. Since
  $3^{n-1}\le F(v)<3^n$ there are at most three possible $P$ for
  each $v$. Each such positive integer fixes the prefix without
  leading zeros. Apply (1) with $T=0$ for each of these choices.
* If both rows start with one, cut immediately before the next nonzero
  letter. The prefix now consists of 3 followed by zeros, so both
  binary values equal $T=2^j$ for some $j\ge0$. Again arrange $v_1=1$.
  We have $x=T(F(u)+F(v))+B(u,v)$. Since
  $T3^{n-1}\le x<(2T+1)3^n\le3T3^n$, only a bounded number of powers
  of two are possible for each $n$. Apply (1) to each with
  $z_v=x-TF(v)$.

In both cases $n\le 1+\log_3 x$, and summing (1) over these suffix
widths is geometric. This gives the claimed exponent. The second
case cannot be dropped. A 3 followed by zeros and a final 1 has
$B=2^{N-2}$ at total width $N$, and $N$ can far exceed $1+\log_3 B$.

**Inverse.** Use the same two cuts, now with $k$ nearest $2n/3$
in the front calculation. For each $v$ and candidate prefix tabulate
the $2^{n-k}$ possible suffix sums with their words in sorted order.
Each of $O(2^{k/2})$ initial settings then uses greedy subtraction
and a binary search, reporting every matching suffix. This costs
$2^{4n/3}$ times a polynomial in $\log(2+x)$ across all $v$, plus
output cost. The latter is smaller by (1). For fixed terminals,
compute the other coordinates by the finite-state
[run calculation](chan-pak-spliced-independent-apices.md) on each
returned word and compare the exact height with the target.

## 3. Finite boundary

**FINITE-EXACT.** Over all widths, $1\le x\le19683$ gives 1,557,341
marked words. The largest fiber has size 260, only at $x=17739$.
For $1\le x\le243$ the 6,248 words give 6,231 distinct ordered
pairs of multiplier and base height using the block $(809,17560,177435)$.
At the primitive gap $480$ the complete list of base heights is
$421065,424301,441861,456185,473745$.
These statements concern the two-apex chain construction, not all
exteriors giving the same gap.

Run `python3 -B 04-computation/experiments/chan_pak_quintic_fiber_bound.py`
for the [enumeration and inverse](../04-computation/experiments/chan_pak_quintic_fiber_bound.py).
It compares both enumerations against direct words through $x=81$.
A strong word at width $N$ and positive $B$ has a cross pair using
the first site, giving $B\ge 2^{N-2}$, so this independent check
needs only widths through eight.
