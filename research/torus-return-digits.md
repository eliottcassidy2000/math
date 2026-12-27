# A ternary correction for the three missing classes and a limit on exact returns

**PROVED with FINITE-EXACT certificates.** Let $H$ count directed
Hamiltonian paths and call $L$ a start when one arc reversal takes a
strong tournament of height $L$ to another strong one of height $L+2$.

* A single new preparation with the same level-11 module fills **all
  nine** readings of the midpoint divided by 96 modulo 9. These include
  the three missing starts $383,479,863\bmod864$.
* Given any prime $p\ge5$, every odd start residue occurs modulo
  $2^i3^j7^c p^d$, for arbitrary nonnegative exponents. Four small
  preparations suffice. A fixed-scale ternary step gives exactly ten
  choices for each digit. At depth $j$ this gives at least $10^j$
  different physical starts in the prescribed class.
* The exact starts $p,7p$ occur for all three representatives
  $p=383,479,863$. The six finite witnesses use separate boards.
* There is also **one unbounded family** which approaches $p$ and
  $7p$ to every depth in those moduli for every prime in the three
  classes. Yet in **each class**, a relative lower density greater
  than $99.7\%$ of primes admits **neither** exact endpoint in this
  family, even allowing any common integral linear readout of its
  prepared registers with step two. This last assertion still holds
  on explicit subprogressions excluding the other 121 fixed preparations.

**OPEN.** These results do not settle
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
The proposed exceptions 7 and 21 have coordinates 1 and 8 under
$N=2n+5$, i.e. $n=(N-5)/2$. An ordinal sum multiplies path counts.
Proving realizability of $p$ and $7p$ for all primes $p\ge5$ other
than 7 would therefore suffice for the positive direction, using
the finite cases 49, 63 and 343 verified below. Indeed 3 is realized
by a triangle, and any exponent of 7 above one is a sum of twos
and threes. A remaining single 7 can be paired with any prime at
least five other than 7, or with $3^2$ using 63. This leaves just
the proposed exceptions. The restriction to a prescribed step two
is stronger than the original question.

The [two-arc construction](torus-free-binary-starts.md) now escapes
all the divisors of §6 at once while retaining the thirty choices
of §2. The one-arc results here keep their original scope.

## 1. Preparing the difference before the height

Use the [four registers and transfer formulas](torus-return-heights.md)
$(h,e,u,g)$, respectively total paths, paths ending at the root,
paths with entry to the root unrestricted, and paths after deleting
the root. Each site loses to every older vertex except that a K or M
site beats the current root. M moves the root to that new site.
P loses to everyone. Their actions are
$$
 P=(h,0,2u,g),\quad K=(h-e+u,g,2u-g,g),\quad
 M=(h-e+u,h-e,h+u,h).
$$
Words are chronological. The useful equality is
$$
             MK=PM=(h+2u,h,h+2u,h).
$$
Thus it suffices for the marked arc to change $(h,u)$ by $(6,-2)$.
The signed half difference then becomes $v=(1,3,1,3)$.
For example, use outmasks $(54,60,56,49,32,0)$ with root zero and
reverse the comparison of 0 and 4. The two $(h,u)$ pairs are
$(5,28),(11,26)$, giving **61 and 63** after MK.

On the plane $(h,g,h,g)$ write $D=3h-g$ and let $C$ be the midpoint
of the two heights. The common scale $D$ is unchanged by the marked
reversal. The endpoints are $C-1,C+1$. A closed word preserves this
plane and sends $v$ to $\epsilon v$, $\epsilon=\pm1$. Its action is
$$
          (C,D)\longmapsto(\epsilon C+bD,mD).
$$
Check both basis vectors $v,(0,-1,0,-1)$ to recover these integers.
The [earlier construction](torus-return-heights.md#3-closing-the-gain-equation-under-iteration)
proves that the MK-ending words used here preserve strong connectivity.

Here are the four small preparations. They use MK once before any
closed words. The scale is $2(h+3u)$. The
[checker](../04-computation/experiments/torus_return_digits.py)
gives all masks in SMALL, verifies the reversal and recomputes the
extended boards independently.

| $h$ | $u$ | $L$ | $D$ | $L\bmod4$ |
|---:|---:|---:|---:|---:|
| 5 | 28 | 61 | 178 | 1 |
| 133 | 172 | 477 | 1298 | 1 |
| 23 | 106 | 235 | 682 | 3 |
| 131 | 176 | 483 | 1318 | 3 |

In each pair the scales have gcd two. Each has valuation one at two
and is coprime to 21. Thus after prescribing $L\bmod4$, we can still
avoid any given $p\ge5$ in $D$.

## 2. A thirty-way ternary step

For a word of total sign $s$ use the coordinate
$x=(sC_{\rm out}-C)/(2D)$. Prefixing a letter to an existing tail
acts on its coordinate $t$ by
$$
                 t\longmapsto\epsilon b/2+\epsilon m t .
$$
Use the positive letters below. A site j is the four-vertex board
with outmasks $(2,12,9,1)$ and contact mask 9. All the other named
boards are in BOARDS in the [base checker](../04-computation/experiments/torus_return_heights.py).

| letter | chronological word | $b$ | $m$ |
|---|---|---:|---:|
| A | jMK | 28 | 78 |
| B | PKPKKMK | 30 | 82 |
| J | VPPKMMMK | 81152 | 219922 |

AB increases the midpoint by $42D$ relative to BA. The three orders
BBA, BAB, ABB have normalized offsets from BBA of
$0,21\cdot82,21(82+1)$ at the common scale $78\cdot82^2$.
After dividing by 21 these cover the three residues modulo 3.
The shift by a factor of 3 is real. These permutations alone cannot
change the lowest ternary digit of $x$.

**Repair.** Take all 30 permutations of ABBJJ. Modulo 3 the three
maps on $t$ are respectively $2,t,t+1$. Thus the digit equals
$2+$ the number of Js before A, taken modulo 3. For each placement
of the two Bs there are exactly three possible ranks of A among
A,J,J. Each digit occurs ten times. The common multiplier is
$$
 Q=78\cdot82^2\cdot219922^2=25366448111847648,\qquad v_3(Q)=1 .
$$
All thirty constants $a_w=b_w/2$ are distinct and in $[0,Q)$ by
direct evaluation. For $j$ steps the total is
$$
 x=a_{w_0}+Q a_{w_1}+\cdots+Q^{j-1}a_{w_{j-1}}+Q^j t .
$$
For a target modulo $3^j$ choose the first digit, subtract it, divide
by three and invert $Q/3$ modulo $3^{j-1}$. Induction gives **exactly**
$10^j$ permutations of blocks at that residue for any integer tail.
Distinct choices stay different even if each gets a different tail,
by uniqueness of the ordinary base-$Q$ digits modulo $Q^j$.

A second triple is needed when $p\mid Q$. Use the same letters with
the following replacement data.

| letter | word | $b$ | $m$ |
|---|---|---:|---:|
| A | jMMKPKKKMhMK | 84358 | 230232 |
| B | UKMMMK twice | 104394708 | 283114276 |
| J | PKPKPKPKPKPKKPKMPKMKUKMMMK | 3185124854 | 8637929968 |

The same thirty checks hold. The two products $Q$ have gcd **96**,
and both are units at seven. The cost per ternary step is 50 or 136
sites respectively. The checker verifies every permutation and all
81 fibers at depth four in each system.

## 3. Returning to the original level-11 module

Keep the minus and plus Paley boards with loss masks 238 and 882 in
[the level-11 wedge](torus-eleven-wedge.md). For one preparation use
the exterior and word

    T = (238,252,24,240,225,196,132,4)
    Y = 245, root = 5
    PPKKKMMPPKMMPPKMMPKPKKMPMMMMPKPM

Here $Y$ is the mask beaten by the module. Three visits suffice
because a return requires a distinct vertex on each shore of the
original exterior and the new sites send no return. The checker
evaluates the three filling weights $(2834747,61596018,618485178)$
and signed weights $(1,60,-300)$ on the exterior counts. It obtains
$$
 C=61553892215952080064,\qquad D=167030970768647109120.
$$
Since $96\mid C$, $48\mid D$ and $v_3(D)=1$, the new midpoint
divided by 96 equals $C/96+(D/48)x\equiv6+4x\bmod9$.
One block of the first alphabet gives all nine readings. In particular

| word | midpoint divided by 96 mod 9 | $L\bmod864$ |
|---|---:|---:|
| BJJAB | $4$ | 383 |
| BBAJJ | $-4$ | 479 |
| BBJAJ | $0$ | 863 |

These three are equally large in vertex count and have identical
final $D$. Their integer heights differ.

**Uniform version.** The [34 preparations](../04-computation/experiments/torus_digit_starts.txt)
give two rows for each $a=0,6,\ldots,96$. Each line is $a$, a
sign $s$, mask $Y$, root, preparation word, then the exterior outmasks.
In each pair $sC\equiv a\bmod192$, $v_3(D)=1$, $7\nmid D$, and the
two scales have no common prime above three. Either total sign can be
requested by putting a fixed negative word at the end if needed.
Reflecting $a$ covers every multiple of six modulo 192.

Consequently for every desired $L\equiv5\bmod6$ choose the sign and
a row with $p\nmid D$ so that $sC\equiv L+1\bmod192$. To attain
$L$ modulo $64\cdot3^j7^cp^d$ it suffices to solve
$$
             2Dx\equiv s(L+1)-C\pmod{64\cdot3^j7^cp^d}.
$$
The gcd divides 192, so this is soluble. In particular the level-11
construction itself has **no further missing ternary level** at
this fixed binary precision.
## 4. Simultaneous congruences and physical multiplicity

Let
$$
 \mathcal B=\{5,13,17,41,47,53,83,101,179,181,2389,8287,64171,109961\}.
$$
Take $M=7^c p^d G^e$ where $G$ is any positive integer coprime to
six and to every prime in $\mathcal B$. Allow $G=1$. For any
$x\bmod 2^i3^jM$ we can realize this normalized coordinate with
either specified total sign, in at least $10^j$ ways with distinct
heights and equal scales. Here is the construction.

1. Use the [binary rows](torus-return-heights.md#4-binary-choices-and-a-ternary-correction)
   one digit at a time. Each row has two scales of gcd two, each of
   valuation one at two and prime to 21. Choose a scale prime to $p$.
   Its other odd prime divisors belong to $\mathcal B$. Subtract the
   constant, divide by two and invert the odd part. This fixes a
   common prefix and leaves a target modulo $3^j M$.
2. Use Section 2 to take the next $j$ digits. The chosen multiplier
   is a unit at $M$. In each of the $10^j$ branches a target modulo
   $M$ remains. All branches have the same multiplier.
3. Use the three positive swap pairs $(0,1),(1,2),(0,3)$ in SWAPS
   of the base checker. Write their two maps as $a+Qt,a'+Qt$ with
   the pair-specific $Q$. The products $Q|a-a'|$ have gcd 96 and
   no factor 7. All their prime factors above three and the analogous
   scale factors from steps 1 and 2 are in $\mathcal B$. One pair
   therefore has $Q(a-a')$ invertible modulo $M$.
   For $M>1$ let $d_0$ be the order of $Q\bmod M$. Take
   $(M-1)d_0$ copies. Swapping at positions $0,d_0,\ldots,(M-2)d_0$
   gives all $M$ residues by choosing how many swaps to make.
   This works with any fixed tail, so use the empty tail or the
   negative word PKPKPKPKPKPKKKMMMK as needed. The latter has even
   $b$. For $M=1$ only this sign choice is needed.

The proof in [the earlier swap estimate](torus-return-heights.md#4-binary-choices-and-a-ternary-correction)
also gives $O(\log(2M)\log(2+\log M))$ sites for step 3 since it only
uses the unit condition. The total cost after preparation is thus
$O(1+i+j+\log(2M)\log(2+\log M))$. The chosen tails cannot merge
different ternary addresses by Section 2.

For the small bank put $G=1$ and use positive sign. The condition
$2Dx\equiv L+1-C$ has the required factor of four by Section 1.
This proves the arbitrary odd start assertion, with all $j$ ternary
digits available. In Section 3 use the same procedure on one
solution class for $x$. One can always impose extra precision on $x$
and so use all $j$ steps even if fewer are necessary. We have also
obtained the extra factor $G^e$ for the level-11 bank provided the
selected scale is coprime to $G$. The adjustable family below
guarantees that coprimality.

## 5. An unbounded choice before the plane

A fixed preparation imposes an exact divisibility restriction.
An integral linear readout common to the two boards restricts on
the plane to $\alpha h+\beta g$. Its step has absolute size two
if and only if $\alpha+3\beta=s\in\{-1,1\}$. Thus the possible
midpoints of all such rows are exactly
$$
                           C'=sC+bD,\qquad b\in\mathbb Z.           \tag{1}
$$
Every physical continuation built from the common linear register
edits and retaining the final step is included, even if intermediate
steps change. The converse only constructs a linear row.
For any finite list with $8<C<D-8$, taking $p\equiv1$ modulo all
its scales prevents (1) from producing either $p$ or $7p$ as an
endpoint. The possible target midpoints would reduce to $0,2,6,8$.

**New preparation.** Use the nine outmasks

    366 252 504 432 481 448 392 257 2

with root 1. Reverse the comparison of 0 and 3. The two registers
are $(1049,71,1743,71)$ and $(1055,69,1741,69)$. The signed half
difference $(3,-1,-1,-1)$ is fixed by K. On each actual board
$e=g$, so K doubles $u-g$ and adds its previous value to $h$.
After $K^r MK$, for any integer $r\ge0$, we have
$$
 C_r=5016\cdot2^r-480,\qquad
 D_r=4d_r,\quad d_r=3344\cdot2^r-205,\qquad
                        2C_r+345=3d_r.                           \tag{2}
$$
At $r=5$ the endpoints are the primes 160031 and 160033.
The boards are strong before the edits. Each K site can reach the
root, and MK preserves strong connectivity.

**No modulus obstructs the linear rows.** Given any odd $m$ choose
$r\equiv-4\bmod\varphi(m)$ with $r\ge0$. Then $d_r\equiv4\bmod m$,
since $3344/16-205=4$. This uses a negative exponent only in the
unit group. For any modulus with odd part $m$ we can realize every
odd endpoint residue by (1). Choose the adjacent midpoint divisible
by four. Then $\gcd(D_r,2^i m)=\gcd(4,2^i)$ divides the required
difference. This is a statement about unrestricted integer rows.

**Physical version.** For every $p\equiv-1\bmod8$ prime and every
$G$ as in Section 4, actual strong pairs have $p$ as lower endpoint
and, separately, $7p$ as upper endpoint **modulo**
$$
                          2^i3^j7^cp^dG^e                       \tag{3}
$$
for all nonnegative exponents. Indeed choose $t=\varphi(21G)$ and
$r=(-4)\bmod t$. Both $d_r,d_{r+t}$ are 4 modulo $21G$ and their
gcd is one. A common prime would divide $2^t-1$ because
$\gcd(3344,205)=1$. Then $t\mid r+4$ would force $d_r\equiv4$
at this odd prime, impossible. Choose the scale avoiding $p$.
Each required midpoint is zero modulo eight, as is $C_r$.
The gcd of $2D_r$ with (3) is just its shared factor at two,
at most eight. Now apply Section 4. The two choices of $r$ depend
only on $G$. For $G=1$ the clock can be shortened further by using
$r=0,2$, whose $d_r$ are 3139 and 13171, coprime to each other
and to 21.

**Physical replay.** For each of the three representatives the checker
uses $r=0$ and solves both targets modulo $864\cdot7p$. It selects
two binary and three ternary digits, then fills the remaining
residue by prepending swaps. It evaluates the full word on both
original register vectors. For $p=383,479,863$ respectively these
examples have 475, 496, 517 vertices. Their nonzero integer quotients
have 133, 138, 144 decimal digits. These are examples of the size
loss, with no minimality claim.

## 6. A density obstruction at quotient zero

**PROVED.** Fix $a=383,479$ or $863$ and take primes $p\equiv a\bmod864$.
Optionally require also $p\equiv1\bmod G$ with $G$ as in Section 4.
Among these primes, the relative upper density for which **some**
$r\ge0$ and **some** linear row (1) produce **either** $p$ or $7p$
as an endpoint is less than $3/1000$. Relative densities here use
counts of primes up to $X$, then $X\to\infty$. This includes
continuations with arbitrary numbers of register edits from the
prepared plane. It makes no assertion for nonlinear operations or
for other starting data.

**Proof.** Since the midpoint must be zero modulo four, it must be
$C'=p+1$ or $7p-1$ respectively. Combining (1) and (2) gives the
integer factorization
$$
             2C'+345s=(3s+8b)d_r.                             \tag{4}
$$
For a multiple-of-four midpoint, divisibility by $d_r$ is even
sufficient for an integer row of sign $s$, since $d_r\equiv3\bmod8$
and the quotient in (4) must be $3s\bmod8$. This exposes an
additional factor which a growing congruence precision can miss.

For $(m,k)=(1,2),(7,-2)$ put $B=k+345s$. A necessary condition is
$d_r\mid 2mp+B$. Let $g=\gcd(2m,d_r)$ and $q=d_r/g$. Discard if
$g\nmid B$. Otherwise this prescribes one residue modulo $q$.
Discard also if
$$
                 g\gcd(q,27)\nmid 2ma+B.
$$
Put $P=864G$. For any fixed $r$ a compatible reduced residue has
relative prime density
$$
 \frac{\varphi(P)}{\varphi(\operatorname{lcm}(P,q))}
 =\frac{\varphi(\gcd(P,q))}{\varphi(q)}
 \le \frac{\varphi(\gcd(q,27|2m+B|/g))}{\varphi(q)}.            \tag{5}
$$
Indeed $\gcd(q,G)$ divides $(2m+B)/g$ by $p\equiv1\bmod G$.
The remaining shared factor divides 27 since $q$ is odd.
The fixed-modulus asymptotic is the
[prime number theorem in arithmetic progressions](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf#page=1).
A nonreduced residue can only contribute primes dividing $B/g$,
a fixed finite set.

To justify summing over $r$, first truncate at fixed $R$. In the
remainder with $q\le X^{1/3}$, the modulus $\operatorname{lcm}(P,q)$
is at most $X^{1/2}$ for sufficiently large $X$ with $P$ fixed.
[Brun–Titchmarsh, Lemma 2.6](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1024.pdf#page=6)
bounds the relative count by a constant times (5), uniformly.
For $q>X^{1/3}$ each row has at most $1+X^{2/3}$ candidates.
Only $O(\log X)$ indices are possible because $d_r\le14X+347$ for
a nonzero dividend, and a zero dividend accounts for at most a fixed
finite set. This part is negligible. The summable bound below lets
$R$ tend to infinity, so the limiting upper bound uses (5) without
the extra sieve constant.

For an integer $q\ge1$ we have $q/\varphi(q)\le1+\log_2 q$ by
bounding the $i$th distinct prime factor below by $i+1$ and telescoping.
Also $3139\cdot2^r/7\le q<2^{12+r}$. Hence the four rows together
for $r\ge30$ contribute at most
$$
 \frac{4\cdot27\cdot357\cdot7}{3139}
 \sum_{r\ge30}\frac{r+13}{2^r}
 =\frac{4\cdot27\cdot357\cdot7\cdot88}{3139\cdot2^{30}}.
$$
The checker sums the first 30 bounds exactly with rational arithmetic.

| $a$ | first 30, rounded up | including tail, rounded up |
|---:|---:|---:|
| 383 | 0.002982169 | 0.002989215 |
| 479 | 0.002989472 | 0.002996519 |
| 863 | 0.002897873 | 0.002904920 |

**Excluding the fixed preparations simultaneously.** Take the 83
old preparations, the 34 level-11 rows here and the four small ones.
From every $D$ remove all powers of 2, 3 and the primes of
$\mathcal B$, obtaining $f$. For each row the checker verifies that
neither $\pm C$ equals any of $0,2,6,8$ modulo its $f$. Take $G$
to be the lcm of these 121 integers. It has 1271 decimal digits.
The progression $p\equiv a\bmod864,\ p\equiv1\bmod G$ is reduced
and nonempty by CRT, with infinitely many primes by the same
fixed-modulus theorem. All 121 fail on this progression by (1).
The adjustable construction reaches every depth (3) there. By (5)
it still misses both exact endpoints at relative lower density
greater than $0.997$. Thus even physical matches at all the indicated
prime powers can coexist with failure at the centered quotient.
## 7. Exact witnesses and the geometric checks

**FINITE-EXACT.** There are six actual zero-quotient starts for the
representatives and their sevenfold multiples. FACES in the checker
gives the lower board and two disjoint pairs to reverse independently.
It uses both a subset recursion and direct traversal of all legal
paths. Each of the 24 boards is strong.

| $H_{00}$ | $H_{10}$ | $H_{01}$ | $H_{11}$ | vertices |
|---:|---:|---:|---:|---:|
| 383 | 385 | 421 | 425 | 8 |
| 479 | 481 | 531 | 533 | 8 |
| 863 | 865 | 1173 | 1189 | 9 |
| 2681 | 2683 | 4145 | 4149 | 10 |
| 3353 | 3355 | 3375 | 3389 | 10 |
| 6041 | 6043 | 7677 | 7725 | 10 |

The second row transports the exact step across a second arc flip.
The first row already shows why the inequalities
$H_{00}\le H_{10},H_{01}\le H_{11}$ do not ensure this.
The needed equality is $H_{00}+H_{11}=H_{10}+H_{01}$, equivalently
zero mixed difference. Pairing the marked flip with
the BA to AB **block exchange** gives the four heights
$$
                  L,\quad L+2,\quad L+42D,\quad L+42D+2 .
$$
This always gives zero mixed difference. The second operation changes
a block order and need not be one arc flip. Its increments $(42D,2)$
lie in the open eighth of the plane $x>y>0$. Sorting the absolute
values forgets which operation was the marked flip. The eighth turn
$(x,y)\mapsto(x-y,x+y)$ records the two positive diagonal gaps
between the four heights. Their common midpoint is the barycentre
of either opposite pair. For the six literal flip squares one must
also retain the mixed difference.

Reading the requested Hamiltonian pair at order $n=2r+1$ as counts
$(n,n+2)$, the first five marks $r=2,4,8,16,32$ give **5 only**,
then $(9,11),(17,19),(33,35),(65,67)$. The first statement concerns
this pair. All $2^{10}$ labelled boards on five sites together have
spectrum $\{1,3,5,9,11,13,15\}$. The four later pairs are realized
by one flip on cores of sizes 5,6,7,7 and padded to order $n$ by
an ordinal sum with a transitive tournament. Padding preserves the
two counts and can destroy strong connectivity.

The [first-hundred certificates](../04-computation/experiments/torus_first_pairs.txt)
supply a further 47 strong boards. Each line gives target, signed
step, two vertex labels and the outmasks. The target set consists of
all primes from 5 through 97 except 7, their sevenfold multiples, and
49, 63, 343. Every marked arc changes the height by exactly two in
absolute value. There are 40 increases and seven decreases. Only
the partner of 5 loses strong connectivity.

Three related calculations distinguish what the geometry retains.

* [Circle discrepancy and split masks](torus-circle-burnside.md).
  The eighth turn takes $(32,1)$ to $(31,33)$ and diagonalizes
  the split matrix. On the split mask the binary orbit count is
  odd exactly for a prime. The Hamiltonian sum over labelled fillings
  is then $8\bmod16$, and is zero modulo 16 at a composite.
  Legendre's conjecture would require a nonzero row in every square
  interval. The Gauss disk count alone does not select these rows.
* [Marked subdivisions and tournament enumeration](torus-square-exchange.md).
  The exchange at 64 raises the reciprocal-triangle score by $4/1023$.
  It contributes $1/1023$ to the two-cycle sum. The decisive bit at
  64 comes from four cycles. The condition involving $7\cdot3^k+1$
  is a separate factorization, with its unique square at $k=2$.
* [Three-parent arithmetic on golden roots](torus-dihedral-quintic.md).
  On five labels the barycentre is the midpoint of the omitted pair.
  This selects exactly the matching between the two Petersen
  pentagons. With three labels there is no unique child for a distinct
  triple. The polynomial operation gives a solvable family at higher
  degrees. It supplies no missing Hamiltonian height.

## Replay and scope

Run `python3 -B 04-computation/experiments/torus_return_digits.py`
from the repository root and compare with the
[recorded output](../04-computation/experiments/torus_return_digits.txt).
The small preparations came from screening arc reversals for the
two differences $(6,-2)$, then requiring equality of the two remaining
signed coordinates to $-1$ for the adjustable case. The level-11 search
kept short words with small primitive signed registers and tried MK
and PM endings. These discovery filters make no completeness claim.
The finite proof uses the displayed certificates alone. Each new
exterior is checked by gap enumeration and a second recursion with
labelled visits. All comparisons use actual counts before reduction.

The consequence for the search is precise. To cover all prescribed
primes by this method, new starting scales must vary in a way that
escapes the factorization (4), or an operation must use information
lost on the four-register plane. Adding more ternary digits after
entering that plane cannot by itself fix the problem.
