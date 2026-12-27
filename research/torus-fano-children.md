# A Fano line in each ternary class and a gap at its integer average

**PROVED with FINITE-EXACT certificates.** The first thirty physical
orders in [the ternary construction](torus-return-digits.md#2-a-thirty-way-ternary-step)
contain independent transpositions with the following properties.

* After fixing **any** $j\ge3$ ternary digits, three switches give eight
  different starts at one scale. Their single switches run through
  **any prescribed translate** of $\{0,1,3\}$ in the seven-point
  coordinate below. The two opposite corners coincide there and
  separate at the next power of seven. From depth seven on, the same
  three adjacent swaps work for every target, ending in the $42D'$ swap.
* The three single-switch values have an integral average. In this
  family, the distance from that average to the nearest actual value
  of the same length exceeds $0.9995Q^{j-1}$ in normalized units.

The first result gives a way of choosing a modular child. The second
quantifies what fails on passing to the integer child.

## 1. Which coordinate sees 8, 9 and the Fano line

Use the positive letters $A,B,J$ with maps $x\mapsto a+mx$ given by
$(a,m)=(14,78),(15,82),(40576,219922)$. A block is one of the thirty
orders of $ABBJJ$. All have slope
$$
 Q=25366448111847648\equiv1\pmod{49},\qquad v_3(Q)=1,\qquad v_2(Q)=5.
$$
Modulo seven, $A$ is the identity and $B,J$ fix $5$ with slopes
$5,3$ respectively. Hence every block is the identity there. Define
$d_w=a_w/7$, with $a_w$ the constant of the block. On a concatenation
of $j$ blocks with empty tail use
$$
       y=x/7=\sum_{i=0}^{j-1} Q^i d_{w_i},\qquad
       L=C-1+14D y .
$$
Here $C,D$ are the incoming midpoint and scale. Each word represents
the same physical reversal of size two at its own start $L$. All
words of this length finish at scale $Q^jD$. The numbers $d_w$ are
distinct digits between zero and $Q-1$.

For each prescribed $d_w\bmod3$ the possible $d_w\bmod8$ are exactly
$0,\ldots,6$. For the exclusion, $7d_w\equiv1\pmod8$ would require
an odd first constant, hence $B$. Since $15+82t\equiv1\pmod8$
forces $t\equiv1\pmod4$, a second $B$ is required. Then
$15+82t'\equiv1\pmod4$ needs a third $B$, impossible. The thirty
evaluations give the reverse inclusion.

In four low bits the marks $8=1000_2$ and $9=1001_2$ occur as follows.
The labels are literal residues of $y$, and the first block fixes them
through all later blocks since $16\mid Q$.

| $y\bmod16$ | first blocks | corresponding $y\bmod3$ |
|---|---|---|
| $8$ | ABJBJ, JABBJ | $2,0$ |
| $9$ | BABJJ, BJABJ, BJJAB | $2,0,1$ |

In particular both bits can be requested at leading ternary digit
zero or two. At digit one, $8$ is impossible. This distinction is
lost in the unmarked statement that all three ternary digits occur.

Now put $F=\{0,1,3\}\subset\mathbb Z/7$. Its six ordered differences
are the six nonzero residues once each. Its translates therefore
cover every unordered pair once, giving the seven Fano lines. In
$y$ the line $F$ reads $x\equiv0,7,21\pmod{49}$. Here zero is the
origin. The positive odd conjecture names only 7 and 21 as exceptions.
These are **offset** classes, with the displayed conversion to actual
starts. They do not decide whether the integer endpoints occur.

Already in a single block, fix the two B positions, numbered from
zero, and move A among the three remaining sites. Of the ten triples,
exactly two give translates of $F$ or $-F$ in $d_w\bmod7$.

| B positions | orders by number of Js before A | residues | line |
|---|---|---|---|
| $1,4$ | ABJJB, JBAJB, JBJAB | $3,4,6$ | $3+F$ |
| $0,2$ | BABJJ, BJBAJ, BJBJA | $1,6,2$ | $2-F$ |

The three orders in either row use three different ternary digits.
To keep the digit fixed we use the following larger construction.

## 2. Three transpositions with all ternary digits fixed

**Finite certificate.** For each $t\bmod27$ and $r\bmod7$ one can
choose three pairs of orders $(v_i,w_i)$, $i=0,1,2$, each pair
differing by one transposition of two letters. Write
$$
 b=\sum Q^i d_{v_i},\qquad h_i=Q^i(d_{w_i}-d_{v_i}).
$$
They can be chosen to satisfy
$$
 b\equiv t\pmod{27},\quad b\equiv r\pmod7,\quad
 27\mid h_i,\quad \{h_0,h_1,h_2\}\bmod7=\{1,2,4\},\quad
 49\nmid h_0+h_1+h_2.
$$
The checker enumerates directed transpositions at position $i$ with
$3^{3-i}\mid d_{w_i}-d_{v_i}$, keeps the three different residues
$1,2,4$ and tests the final sum. There are 5,857 choices across
all 189 input pairs. Requiring the last swap to be an adjacent
$AB\leftrightarrow BA$ leaves 1,708 choices covering 172 pairs and
all 27 ternary targets. That swap changes the midpoint by $42D'$
at its incoming scale $D'$ because $14+78\cdot15-(15+82\cdot14)=21$.
The stricter condition does lose 17 marked pairs at this depth.

The eight possible sums $b+\sum e_i h_i$, $e_i\in\{0,1\}$, are
distinct by digit uniqueness. Modulo seven their offsets count
$0,1,\ldots,7$ in binary, so the empty and full corners alone
coincide. They separate modulo 49 by the final sum test. The three
single switches have residues $r+\{1,2,4\}=r+1+F$ whose average
is $r$ in the field of seven elements. The three double switches have
residues $r-\{1,2,4\}$ with the same child. In particular $r=6$
gives the named line $F$. In the [golden barycentre](torus-dihedral-quintic.md)
at size seven, the two triples therefore yield the same root $x_r$.
It is the exponent labels that are averaged.

**Arbitrary depth.** Fix $t\bmod3^j$ and desired child $r\bmod7$.
Choose the first $j-3$ blocks to fit $t$ modulo $3^{j-3}$. There are
exactly $10^{j-3}$ choices, since each next digit has ten orders and
$Q/3$ is a unit modulo three. For prefix value $p$ set $k=j-3$. Ask
the three-block certificate for
$$
 (t-p)/3^k\cdot(Q/3)^{-k}\pmod{27},\qquad
 r-p\pmod7.
$$
Append the resulting cube. Multiplication by $Q^k$ preserves the two
seven-adic readings and shifts the ternary precision by $k$.
Different prefixes give disjoint cubes. For $j\ge4$ this also allows
either first-block mark in the table whenever compatible with $t$,
retaining at least $10^{j-4}$ disjoint cubes per mark.

There is further freedom outside the cube. The $30^3$ unrestricted
triples give between 7 and 36 addresses in **each** class modulo
$27\cdot49$. The same prefix argument therefore gives at least
$7\cdot10^{j-3}$ distinct starts in any joint class of $y$ modulo
$3^j\cdot49$. A ninth address can in particular be requested at
any of the five unused lifts of the repeated corner $r$ modulo 49.
These counts do not force the quotient to vanish.

### One fixed cube works at every depth from seven on

The three swaps can all be adjacent, and the last can always be the
$42D'$ swap, as soon as $j\ge4$. One extra block lets us require
the exact chronological order of offsets $1,2,4$ modulo seven.
In fact from $j=7$ the **same three pairs** work for every target
with only their common prefix adjusted.

| block | off | on | increment in $y$ from the three-block suffix | modulo 49 |
|---|---|---|---|---:|
| first | ABJBJ | AJBBJ | $1737\cdot78$ | 1 |
| second | ABJBJ | ABBJJ | $-1737\cdot78\cdot82 Q$ | 16 |
| third | ABBJJ | BABJJ | $-3Q^2$ | 46 |

Indeed $a_{JB}-a_{BJ}=12159=7\cdot1737$ and $a_{AB}-a_{BA}=21$.
The first two swaps use the two adjacent positions of the middle J
in the same off word. The last lowers the midpoint by exactly $42D'$
with $D'$ the incoming scale of the last block. Every increment is
zero modulo 27 and their sum is 14 modulo 49. Replacing the first
on word by ABJJB instead gives residue 36. It still reads one modulo
seven but makes the sum vanish modulo 49. The position of the swap
matters even within a single word.

Here is the short recursion certifying these thresholds. From the set
of reachable $(t,r)$ at length $m$, prepend each of the thirty digits
$z$ to get
$$
         ((z+Qt)\bmod3^{m+1},\ (z+r)\bmod7).
$$
This is well defined because $3\mid Q$ and $Q\equiv1\pmod{49}$.
For adjacent swaps of types BJ, BJ, AB, the three-block certificate
restricts to 113 pairs and one prepend covers all 567 pairs. Requiring
ordered increments $1,2,4$ gives successive counts 66, 556 and all
1,701 pairs. For the fixed table, start with just $(26,1)$. The next
four counts are 27, 640, 5,054 and all 15,309. At length seven every
pair has at least **24 distinct prefixes**. Applying the earlier
prefix argument gives at least $24\cdot10^{j-7}$ disjoint fixed
cubes per pair for all $j\ge7$. At $j\ge8$ either compatible
four-bit mark may also be imposed on the first block.

## 3. The real average is separated even when it is integral

Let $S$ contain all finite sums of the displayed digits in base $Q$,
including zero. If $y_1,y_2,y_3,z\in S$ satisfy
$y_1+y_2+y_3=3z$, then **all four words agree**. Indeed, including
zero as padding, the minimum of
$$
           |d_1+d_2+d_3-3d_4|
$$
over nonconstant quadruples of digits is exactly three by direct
enumeration. For any nonconstant quadruple of words let $m$ be the
largest position at which their four digits differ. The contribution
there has absolute value at least $3Q^m$. The lower positions together
have absolute contribution at most
$3R(Q^m-1)/(Q-1)$, with $R$ the digit span including padding.
Here $R=671069688011114<0.03(Q-1)$. This proves the claim and gives
$$
     |(y_1+y_2+y_3)/3-z|>0.97 Q^m .
$$
At common length we may omit the padding digit, so
$R=12076190533711<(Q-1)/2000$. The bound then improves to
$0.9995Q^m$.

For the three single switches of any cube above, their values agree
modulo $3^j$. Their average is an integer in the prescribed child
class modulo seven. Their highest digits differ because exactly one
of the switches changes the last block. Thus $m=j-1$ for every
candidate child of length $j$. The same statement holds for the
three double switches. Multiplying the gap by $14D$ transports it
to the actual start coordinates for a fixed preparation. This excludes
exact averaging inside this positive alphabet. It leaves open other
preparations, alphabets and Chan–Pak itself.

**Replay.** Run
`python3 -B 04-computation/experiments/torus_fano_children.py`.
It evaluates all orders from the inherited physical register maps,
checks the line and cube tests, and audits the digit gap independently
of the congruence counts.
