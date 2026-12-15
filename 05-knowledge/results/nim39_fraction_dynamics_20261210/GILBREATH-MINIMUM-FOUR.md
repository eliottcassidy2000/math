# Four unit payments from six on every finite wheel

**PROVED for positive integer half-gaps.** For every finite set of odd
primes, there are arbitrarily large dyadic $Q$ for which the following
construction avoids every prime on that list. Write
$$
 m=Q,\qquad S=2^m-1,\qquad n=(S+2)Q+2,\qquad s=(S+1)Q+1 .
$$
Use adjacent absolute differences $A(t,i)=(D^t g)_i$ and $W_t=A(t,0)$.
There is an input $g_0,\ldots,g_n$ with $g_0=1$, mean $\asymp\log n$
and maximum $3Q+5$. Its successive odd labels, formed by adding the
gaps $2g_i$ to a suitable initial label, avoid all the specified primes.
It has
$$
      A(s,\cdot)=(1^{Q+1},3),\qquad W_{s+1}=\cdots=W_{n-1}=0,\quad W_n=2 .
$$
Following the larger parent back from $W_n$ gives source **six** and
exactly four positive payments, all one, at
$$
            1,\quad 2,\quad Q+2,\quad (S+1)Q+2.                    \tag{1}
$$
Six is the smallest possible source for four positive payments ending
at two. The [paid Nim weight](GILBREATH-SPARSE-PAYMENTS.md) is six,
since the dates have respectively $1,1,2,2$ binary runs of ones.

The quantifiers matter. We choose $Q$ after the wheel, and translate
the labels. These are not consecutive primes. Unlike the
[retimed first failure](GILBREATH-RETIMED-WHEEL.md), earlier wall
safety fails here, already at $W_1=3Q+4$. Even imposing the final wall
word, the four dates and the minimum source together does not turn a
fixed wheel into a proof. The construction also has a long straight
winner, which the [prime deadline](GILBREATH-BINARY-PREFIX.md) excludes.

## One switch without any wheel-size restriction

There is first a stronger local conclusion. For **each** dyadic
$Q=2^b\ge2$ the finite top word
$$
          (6,1,2,\ldots,Q+1,Q+1+e),
     \qquad e=\begin{cases}0&b\text{ odd},\\-2&b\text{ even}\end{cases}
$$
is admissible as a tuple of prime offsets. Its second row is
$(4,0^{Q-1},1)$. Thus the winner pays one at dates 1 and 2 and
another one at $Q+2$, with no other payments. Indeed the two
endpoints advance into the zeros and meet on the last step.

Write $x$ for the odd label just after the six. The labels are
$$
        x-12,\qquad x+j(j+1)\ (0\le j\le Q+1),\qquad
        x+(Q+1)(Q+4)+2e .
$$
Take $x=2\bmod3$ and $x=1\bmod5$. At 3 the last offset is zero
for either parity of $b$. At 5 the last label is $Q^2+2e$, nonzero
in both cases. The other labels are units by direct substitution.
At each odd prime $p\ge7$ the quadratic forbids at most $(p+1)/2$
residues of $x$ by completing the square. Two further exclusions still
leave a choice. Use the Chinese remainder theorem for any finite wheel.
Here $Q$ and the word are fixed before that choice.

## Construct the complete winner

Now let $M$ be the product of the specified odd primes, and choose
$Q\ge8$ a power of two congruent to one modulo $M$. Such powers are
unbounded by periodicity of the units. Start the tape with
$$
   1,\quad 3Q+5,\quad
   \underbrace{3Q+3,3Q,\ldots,9,6}_{Q\text{ gaps}},\quad
   1,2,\ldots,Q+1 .
$$
The six is at $u=Q+1$. Starting from $Q+1$, append alternating
blocks of $Q$ gaps. In the first kind repeat the first word of
offsets below, and in the second kind repeat the second word.
To each offset add $Q-1$.
$$
           (0,-2,0,2),\qquad (1,0,-1,-2,-1,0,1,2).
$$
Stop after $n+1$ gaps. Each full block ends at $Q+1$. The first
differences have constant magnitude two, then one, then two, and so
on, on successive blocks. In particular all gaps on the long tail
lie between $Q-3$ and $Q+1$, proving the size estimates.

It follows by subtraction that row two starts
$$
             (3Q+2,\ 1,\ 0^{Q-2},\ 2,\ 4).
$$
From column $u$ onward it has the four at $u$ and ones precisely at
$u+jQ$ for positive $j$, with zeros elsewhere. At $k=Q+2$ this
suffix becomes $(3,0,\ldots,0)$. The four wins against the first
one on the $Q$th step. Strictly to its right, the binary input is
$Q$-periodic and the dyadic difference is XOR with the shift by $Q$.
Thus the three stays in column $u$ through $s$, paying nothing.
The four itself came from the adjacent first differences five and
one, with the five coming from six and one. This proves the first
three payments in (1).

## Why the last unit is at the stated date

Track columns 1 through $Q$ as a word of length $Q$. For the first
$Q$ steps from row two the neighboring driver in column $u$ is four.
The last entry of the word stays two. The last $Q-1$ entries evolve
as binary XOR after division by two, with the final entry held at
one in scaled units. Equivalently append zeros on the right in
the scaled rule to hold its last bit one. After $Q$ steps this returns
the same scaled word by the dyadic shift identity. The initial one
at column 1 meets zeros and twos only, so at row $k$ the word is
still $z=(1,0^{Q-2},2)$.

For the remaining steps write $F$ for one fold with right driver
three. Let $a=1^Q$. We have
$$
             F^Q a=(2,1^{Q-1}),\qquad F^{Q+1}a=z,\qquad
             F^{2Q}a=a .
$$
Indeed the last entry alternates one and two, and the whole word
stays bounded by two. For parity append a one followed by zeros,
which keeps the driver odd. The dyadic shifts at $Q,2Q$ determine
all displayed ones. The leading two at $Q$ is the first nonzero
entry of $Fa=(0^{Q-1},2)$ advancing left one column per step.
As $s-k=SQ-1$, the resulting word at $s$ is
$F^{(S+1)Q}a=a$.

Column zero is bounded by two by then. While above two it loses
at least one per full period of $2Q$ steps, since its neighbor takes
the value one. At row $k$ it is at most $3Q+5$ and
$\lfloor(SQ-1)/(2Q)\rfloor>3Q+5$ for $Q\ge8$. Once bounded by two
it stays there. Its parity at $k$ is even by the dyadic shift on
row two. From $k$ the only odd positions are 1 and $Q+1$. In
$SQ-1$ steps only the first contributes to column zero by Lucas
parity, since the bit at place $Q$ in $SQ-1$ vanishes. Hence
$W_s=1$. The entire row is now $1^{Q+1}3$. The three beats a one
at $s+1$ and then crosses $Q$ zeros to the wall.

## Two quadratic progressions on the same wheel

As before $x$ is the label just after the six. Modulo $M$ the labels
on both ramps are
$$
       x+j(j+1),\qquad x-12-12j-3j(j+1).
$$
For the second ramp go backwards starting just before the six,
subtracting twice the gaps $9,12,\ldots,3Q+3$. At $j=Q-1$ the
label is $x-12\bmod M$. The two earlier labels are therefore
$x-28,x-30\bmod M$. The forward ramp ends at $x+6\bmod M$.
Each tail cycle adds zero modulo $M$ and visits only
$x,x+2,x+6,x+8\bmod M$, by taking twice the partial sums of the
displayed offsets.

For $p=3,5,7,11,13,17$ use respectively
$x=2,1,3,4,8,2$ modulo $p$, checked by substitution.
At $p\ge19$, to avoid both quadratics it suffices to have both
discriminants
$$
                     1-4x,\qquad 81+12x
$$
nonsquare. Their roots are distinct. For the quadratic character
$\chi$, sum $(1-\chi(1-4x))(1-\chi(81+12x))/4$ over $x$. The
two linear sums vanish and the product sum has absolute value one.
Indeed, after rescaling it is the character sum of $y(y-1)$, equal
to $-1$ by changing to $(y-1)/y$ on $y\ne0$. Removing contributions
of the two roots costs at most one in the normalized sum. Thus at
least $(p-1)/4-1$ choices remain. Removing the three extra exclusions
from $x+8,x-28,x-30$ still leaves one. Choose $x$ odd and sufficiently
large by the Chinese remainder theorem. This finishes the proof.

## Two limits of the construction

**No fixed cap works on all wheels.** For a bound $H$ on the half-gaps,
take the odd primorial $M$ through $2H+1$. Among the odd integers,
the $H$ positions $3,5,\ldots,2H+1\bmod 2M$ are all forbidden.
A gap of at most $2H$ cannot cross that whole string. It repeats
every $M$ odd positions, so a wheel avoiding all those primes cannot
support arbitrarily long increasing words under this bound. This
obstruction concerns the whole input. The chosen source can stay six.

**A local prime test on the opposite side of the switch.** At an
interior row-two four made from six by two unit payments, the pair
of first differences is five and one. Two consecutive row-two zeros
on the five side would force three consecutive first differences five,
so four successive top gaps are all $1\bmod5$, starting from the pair
six and one. Five prime labels then visit every residue modulo five.
This is impossible away from the prime five. Thus a two-sided isolated
four of this type already fails a single wheel, in contrast to the
one-sided zero run used above.

In the modified [sole-switch construction](GILBREATH-SOLE-SWITCH.md),
the opposite level is eight. There is a different constraint. Read
from the zero side toward the eight side. The gaps forming the five
cannot be $(1,6)$, because the next first difference would be 13
and the next gap 19. The steps $1,6,19$ visit all residues modulo
three. With $(6,1)$ instead, the next gap must be 14, and the gap
just before six must be five or seven since its first difference
is one. Seven is excluded by the same test on $(7,6,1)$. Thus for
labels prime to three the local half-gaps are forced to be
**$(5,6,1,14)$** up to reversal.

**FINITE-EXACT.** This local condition is attained. The successive
primes from 103399 to 103451 inclusive are
$(103399,103409,103421,103423,103451)$. Reproduce by trial division
on just this interval.

~~~sh
python3 -B -c 'from math import isqrt; print([v for v in range(103399,103452) if all(v%d for d in range(2,isqrt(v)+1))])'
~~~

**OPEN.** The packet leaves unresolved whether actual consecutive
primes can realize the required long extension on either side or the
four dates in a first wall failure.
