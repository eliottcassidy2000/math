# A prime at a missing E, even after freeing the gap and terminal

**PROVED with finite certificates.** There is a 173-digit prime $p$
for which the [last-site two-apex construction](chan-pak-adaptive-gap.md#1-opening-the-chain-without-changing-the-third-reading)
with the [fixed sevenfold blocks](chan-pak-spliced-independent-apices.md#the-certificate)
does not produce the pair $p,7p$. This holds with **arbitrary ordinary
tournament, arbitrary contact mask, arbitrary gap multiplier and arbitrary
additional terminal tournament**, all of unbounded order. Yet with all
these data except four internal arcs fixed, including the two contact
rows, it realizes $p-2A,p+2A$ and their septuples. Here $A$ is the
usual scaled coefficient of the lower nine. Both rows have no adjacent
ones. Every candidate local reading except $E$ can agree on the two
sides. The required value 26 is the single hole on the even lattice
from 20 to 30, where only $\{20,22,24,28,30\}$ occur.

This is an obstruction to this particular transfer. It leaves the
general Chan–Pak question **OPEN**. In particular the second apex is
required to beat only the last ordinary site in §§1–5. Section 6
separately excludes two unrestricted rows on a suffix after a long
one-row chain, with the original terminal restored. Other transfers,
two rows free from the outset and general tournaments remain open.

## 1. The example and what may vary

Fix the lower and upper multiplier tournaments $B,B'$ of the linked
certificate with one-, two-, three-slot readings $(b_1,b_2,b_3)$ and
$7(b_1,b_2,b_3)$ respectively. Slots may be empty. Allow the terminal
to be $D+B$ for any tournament $D$, including the empty tournament,
and use $D+B'$ for its companion. The plus here is ordinal sum.
Slot readings multiply because each path crosses the cut at most once.
The proof applies in any order of the ordinal factors and uses only
the first three readings of the fixed multiplier.

Let $L$ be the entire ordinary tournament before the last vertex
$\ell$. The apex $a$ beats its chosen contacts in $L$ and also $b$,
the apex $b$ beats $\ell$ only, $L\to\ell$, all ordinary vertices
beat the terminal and the terminal beats the apices. With
$(g,f,P,Q,S,T,E)$ the [ordinal profile](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
of $L$, put $x=P,\ h=g+P-S-E,\ z=g+S$.
For $(\alpha,\beta,\gamma)$ the readings of $D$, the lower count is
$$
 N=-b_1 U+b_2 V+2b_3 W,\qquad
 U=\alpha(2x-h),\quad V=\beta(h+z+x),\quad W=\gamma x.             \tag{1}
$$
This uses the [corrected splice](chan-pak-spliced-independent-apices.md).
The upper count is exactly $7N$.

Define $p$ by (1) at
$$
 (\alpha_0,\beta_0,\gamma_0)=(809,17560,177435),\quad
 (x_0,h_0,z_0)=(301309761,207271771,60).
$$
Thus
$$
 (U_0,V_0,W_0)=(319836330559,8930692755520,53462897443035).
$$
**FINITE-EXACT.** PARI/GP's `isprime` returns 1 at
```
79196779898095992493629399154990831330445519421796531565788715775494163796820673303004093222131260707522777891668141094937836840537130459573978415196102051225662063290183897
```
which is the integer defined above.

Take the lower nine from the [quintic pair](chan-pak-quintic-gaps.md)
for $D$. For $L$ take a transitive prefix with contact bits
$10101010010010000100$ (binary $v=697476$), followed by one of these
strong sixes in bit-row notation, marking mask 34 on either.

| outgoing rows | $g,f,P,Q,S,T$ | $E$ |
|---|---|---:|
| 38, 28, 24, 49, 33, 6 | 45, 432, 129, 258, 15, 30 | 28 |
| 22, 44, 24, 49, 34, 5 | 45, 432, 129, 258, 15, 30 | 24 |

The rows differ by reversing the cycle $0\to5\to1\to4\to0$.
The prefix has profile $(1,1048576,v,912810,0,0,90302)$.
In both cases $x=432v+129=x_0$, $z=60$. The hypothetical local
$E=26$ gives $h=h_0$ by the product formula. The two actual heights
are $h_0-2,h_0+2$. Thus with $A=809b_1+17560b_2$ the two counts
are $p-2A,p+2A$. Replacing $D$ by the other nine adds $480b_3x_0$
on either side. All hosts are strong since the first ordinary
vertex is a contacted singleton and the terminal returns to both
apices. In particular weights, Nim sums and even the absolute
contact sets agree. This example came from asking which missing
digit of the [two-triangle inverse](chan-pak-six-45.md) could itself
give a prime.

## 2. The target forces all three integer coefficients

If $x=0$, the count is divisible by $\gcd(b_1,b_2)=234610489$,
which does not divide $p$. This also handles an empty $L$ directly
from the two-apex formula. For $x>0$ there is an important estimate
with **no bound on component sizes**. Fix any one contact. Split
each Hamilton path immediately before this vertex. The resulting
ordered pair is counted by $P$ and recovers the original path by
concatenation. Hence
$$
              g\le x,\qquad 1\le z\le2x,\qquad
              1\le h\le g+x\le2x .
$$
Since $\alpha\le\beta\le\gamma$, we get $0\le U\le2W$,
$V\le5W$ and $V\ge U/2$. The multiplier readings satisfy
$$
  b_2>2b_1,\qquad 5b_2 W_0<2b_3,\qquad 2b_1 W_0<b_2 .
$$
Consequently $2b_3 W<N\le(2b_3+5b_2)W$.
This forces $W=W_0$ if $N=p$, first excluding all $W>W_0$
and then all $W<W_0$. With that equality, $|U-U_0|\le2W_0$
forces $V=V_0$ by (1), then $U=U_0$. This is an integer
separation argument using the actual sizes of the three weights.

## 3. The slot triple is forced even without an order bound

The possible $\alpha,\beta,\gamma$ divide $U_0,V_0,W_0$
respectively. Their factorizations are
$$
 \begin{aligned}
 U_0&=809\cdot395347751,\\
 V_0&=2^6\cdot5\cdot439\cdot63572699,\\
 W_0&=3^3\cdot5\cdot3943\cdot100436587 .
 \end{aligned}
$$
For nonempty $D$ require
$$
 \beta\ge2\alpha,\qquad \gamma\ge3\beta-3\alpha,\qquad
 3\mid\gamma,\qquad
 \beta\equiv(-1)^e\alpha\pmod3,\quad
 \gamma\equiv3^e\alpha\pmod8
$$
for the *same* $e\in\{0,1\}$, and require $4\mid\beta$ except
at $(1,2,3)$. The inequalities count covers with exactly one or
two nonempty slots. The congruences follow directly from
[THM-002, odd-cycle collection formula](../01-canon/theorems/THM-002-ocf.md).
Indeed assign each vertex to one of $j$ slots and expand the path
count in each color class. Each collection of disjoint directed
odd cycles contributes $2^{\#\text{cycles}} j^{d}$, where
$d=|D|-\sum_C(|C|-1)$ counts cycles and uncovered vertices together.
Thus every exponent is positive and of parity $e=|D|\bmod2$.
At $j=2$ any term of degree one has even coefficient unless $|D|=1$.
The empty $D$ is handled separately as $(1,1,1)$.

For each survivor set
$$
 x=W_0/\gamma,\quad h=2x-U_0/\alpha,\quad z=V_0/\beta-h-x .
$$
Require $h$ odd, $1\le h\le x+z$ and $1\le z\le2x$.
**FINITE-EXACT.** Of the $4\cdot56\cdot32=7168$ divisor triples,
only $(809,17560,177435)$ survives, giving $(x_0,h_0,60)$.

## 4. The last component forces the hole

An arbitrary tournament splits as an ordinal sum of strong
components, since all edges between two components point the same
way and the condensation is a transitive tournament. Now $g+S=60$
implies $g\le60$. Each component therefore has at most 60 paths.
For completeness the following short enumeration removes any
need to assume an upper bound on component order.

* Every strong tournament on more than three vertices has a strong
  subtournament on one fewer vertex. Take a largest proper strong
  induced subtournament containing at least three vertices, which
  exists by a directed triangle. If at least two vertices lie
  outside, each is uniform to it by maximality. Strong connectivity
  gives a pair $u,v$ with the subtournament beating $u$, $u$ beating
  $v$, and $v$ beating the subtournament. Adding the pair gives
  the full tournament by maximality. Delete any one old vertex.
  The remaining old vertices are still connected through $u,v$.
* Inserting a vertex into a path is always possible, either at an
  end or at a transition from beating the new vertex to losing to
  it. Distinct paths remain distinct. Hence deletion never increases
  the path count.
* Starting at the triangle, extend every retained strong representative
  in every nonuniform way, retaining counts at most 60 and identifying
  isomorphic results by all permutations within sorted score classes.
  **FINITE-EXACT.** The numbers retained at orders three through nine
  are $1,1,6,35,66,23,0$. The empty last level and the preceding
  two facts exclude every larger order. Also allow the singleton.

For a final component $R$ and preceding word $J$, the product
identities now give two severe tests
$$
      g_J=60/(g_R+S_R)\ \text{a positive odd integer},\qquad
      x_0\equiv g_J P_R\pmod{f_R}.
$$
**FINITE-EXACT.** Over all retained types and masks, the only
$(g_R,f_R,P_R,S_R,g_J)$ are
$$
                (3,12,3,1,15),\qquad (45,432,129,15,1).
$$

For the triangle in the first case $Q_R=6$. Thus
$P_J=(x_0-45)/12=25109143$. By the height rule
$$
 h=g_R h_J+g_J(h_R-g_R)+P_JQ_R+S_JT_R,
$$
$h_0\equiv1\bmod3$ forces $3\nmid S_J$. The last component of
$J$ must therefore have product divisible by three, since otherwise
the factor from everything before it in $S_J$ is divisible by three.
As $g_J=15$, that last product can only be 3 or 15. The same
last-digit test excludes both. A triangle would force $3\mid P_J$.
At product 15 the possible $f$ are $108,120,216$. The first and
last give residue 7, smaller than the minimum positive digit 15.
At $f=120$ every digit is a multiple of three. These checks also
run directly over all masks in the certificate.

In the second case $g_J=1$ forces a transitive prefix, and its
digit is $(x_0-129)/432=v$. Leading zeros just add sources before
the contact apex and preserve $h_J,S_J$. The surviving sixes have
$(Q_R,T_R)=(258,30)$ and **exactly**
$$
                E_R\in\{20,22,24,28,30\}.
$$
The required $h_0$ would force 26. This excludes $N=p$, hence
also the corresponding upper count $7p$, for every allowed choice
of the two tournaments and every gap.

## 5. Where the four enters

The four reversed comparisons in §1 have a common support of
four vertices. They form a directed Hamilton cycle on that support.
Both orientations therefore induce the unique strong four, the
same abstract tournament used as the movable tile. To see uniqueness,
the four-cycle leaves just two diagonals. Rotating the cycle acts
transitively on their four possible orientations. The two boards
of §1 keep the diagonals, all outside comparisons and the contact
set fixed. The location of that four inside a strong six changes
the internal split count. Treating it as a separate ordinal block
would lose those outside comparisons. The triangle case above shows
why even a change of component decomposition cannot supply the
missing integer.

## Reproduction of the last-site exclusion

Run `python3 -B 04-computation/experiments/chan_pak_empty_center.py`
with PARI/GP available. The checker derives the prime from the fixed
slot certificates, verifies its primality, tries every divisor triple,
builds all the small-count strong components and checks all surviving
mask profiles. It also checks the four changed arcs and both realized
sides. This is a counterexample to universal completion by this
specific last-site transfer, including the freedom to replace $D$.
The theorem does not claim $p$ or $7p$ is absent from the Hamilton
spectrum of all tournaments.

## 6. Allow both apices to move throughout an arbitrary suffix

**PROVED with a finite certificate.** Keep the same prime $p$, now
fixing the original terminal triple $(809b_1,17560b_2,177435b_3)$.
Allow the ordinary part to be a chain followed by **any tournament**
$R$. On the chain only the first apex has wins, prescribed by
the bits of *any* $v\ge 2^{19}$ in big-endian order. On $R$ both
apices have arbitrary contacts. Allow either arc between the apices.
All ordinary sites beat the terminal and the terminal beats both
apices. Then $p$ is still impossible. Thus even replacing the
entire suffix of the example, including $\ell$, does not work.
Here the chain has at least twenty sites from its first contact.
This condition and the terminal restriction are specific to §6.

### A quotient forced by the third coefficient

Write $a,b,c$ for the three fixed terminal readings in this section
and $c_1,c_2,c_3$ for the integer coefficients on them. The
[corrected two-apex expansion](chan-pak-spliced-independent-apices.md#the-attachment-and-its-three-coordinates)
uses three ordered path gaps on ordinary vertices, before, between
and after the two apices. It applies to a nontransitive $R$ by
counting all directed paths on each assigned subset in that block.
The terminal still enters only at the ends of the three gaps.

Write $J,I$ for the contacts of the first and second apices on $R$.
Let $F$ count ordered three-slot path covers of $R$ where one
designated slot starts in $I$. Let $M$ additionally require a
second designated slot to start in $J$. Then
$$
                    c_3=2X',\qquad X'=Fv+M .                       \tag{2}
$$
Indeed with three nonempty terminal runs, the paths immediately
following the apices must start at contacts. The path following
the second named apex must start inside $R$. Of the other two
slots, the one following the first named apex either starts in
the chain, giving its $P=v$ ways on the chain and $F$ ways on $R$,
or uses only $R$, giving $M$ ways and leaving the chain in one
other slot. Swapping the apex order gives the same count.

If $I$ is empty, $c_3=0$ and the common divisor of $b_1,b_2$
excludes $p$. Otherwise $0\le M<F$ because the extra slot can be
empty. By the nonnegative expansion on nonempty terminal runs,
$$
               2X'(c-3b+3a)\le p<2(x_0+1)(c-3b+3a).
$$
The strict upper bound is integer arithmetic with the fixed data
of §1. In particular $X'\le x_0$, $v$ has at most 29 bits and
$F\le\lfloor x_0/2^{19}\rfloor=574$. If $z\in I$, putting $z$
alone in its slot leaves $K_2(R-z)$ possibilities for the other
slots. This is at least $2^{|R|-1}$, so $|R|\le10$.

In fact all three coefficients must agree with
$$
             (h_0-2x_0,\ h_0+60+x_0,\ 2x_0).
$$
There are at most $2\cdot3^{39}\cdot10!$ arrangements of the
ordinary paths and apex order. For each, the coefficients from
the run expansion have absolute values at most four by the
[output formula](../04-computation/experiments/chan_pak_two_apex_23_61.py)
for three gaps. Put $D_*=8\cdot3^{39}\cdot10!$. This also bounds
the three target coefficients. Since $2D_*(a+b)<2c$ and $c_3$
is even, its equality is compulsory. Then $2D_*a<b$ forces equality
in the other two coordinates. In particular $v$ and $M$ are now
the quotient and remainder of **the known** $x_0$ divided by $F$.

### Exhaust the suffix without an order-ten tournament catalog

Every strong component of $R-z$ has $K_2\le574$ by multiplicativity.
A strong component of order $k\ge3$ has at least $k-2$ cyclic
triangles. Delete one vertex leaving a strong tournament as in §4.
The removed vertex has both wins and losses in the remainder, so
a directed path there from a win to a loss gives a triangle through
it. This proves the count by induction. The odd-cycle formula in
§3, retaining only the empty collection and single triangles, gives
$K_2\ge 2^k+(k-2)2^{k-1}=k2^{k-1}$. Hence $k\le7$.
Enumerate these components by extending the complete list through
six, and form all ordinal words at product at most 574. Reinsert
$z$ with each possible neighborhood. Mark it as one of the second
apex's wins, then enumerate both masks subject to (2).

**FINITE-EXACT.** The numbers of retained cases with a distinguished
$z$ at suffix orders 1 through 10 are
$$
           2,\ 8,\ 21,\ 43,\ 268,\ 731,\ 515,\ 194,\ 40,\ 2 .
$$
They can overcount isomorphic or multiply marked suffixes. Compute
the two orders of traversal for each of the two orientations of
the apex arc. The checker combines the initial chain states with
the first and last vertices of each nonempty suffix path. None of
the 3,648 oriented cases realizes the target. When the first two
coefficient errors agree, the least absolute common error is two,
and both signs occur.

Run `python3 -B 04-computation/experiments/chan_pak_free_suffix.py`.
This extension keeps the multiplier and the original nine-vertex
terminal triple. It does not combine the free terminal of §§1–5 with two
free apex rows.
