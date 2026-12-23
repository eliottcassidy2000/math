# An interior four-contact switch with a sharp bound on every exterior

**PROVED, with a finite certificate.** A single eleven-vertex ordinary block gives
an exact change of 144 at one site per free four-letter input. The ordinary
counts can both be coprime to 144 at every width. The block can be placed
anywhere in the word. Even if one allows arbitrary returns between exterior
vertices, the absolute change never drops below 144 for this switch. With a
return it is at least 192. Both bounds are sharp.

This removes the forced factor three of the
[seven-vertex prefix](chan-pak-two-apex-prefix-transport.md). The gain is
larger. An exact step of two with the same freedom, and unrestricted Chan–Pak
coverage, remain **OPEN** here.

## A general switch from three matching levels

Let $D$ be an ordinary tournament with a group $G$ of automorphisms. For a
subset $A$ of vertices its level $j$ records, in every $G$-orbit of $j$-subsets,
how many of the subsets lie inside $A$. Suppose $A$ and $A'$ agree at levels
1, 2 and 3. Introduce two apices $a,b$ and choose either direction of their
edge. In $D$ let $a$ beat exactly $A$. Let $b$ beat $A$ or its complement.
Keep this convention when replacing $A$ by $A'$.

Take an arbitrary exterior tournament $W$. Each vertex of $W$ must see all
of $D$ the same way, but the direction may vary by vertex. Contacts of the
apices to $W$ are entirely free, held fixed during the replacement. Write
$H$ for the number of directed Hamiltonian paths, with the empty path counted
once. The change in $H$ is independent of all the exterior apex contacts,
of the apex edge, and of the choice between the equal and complementary
second row.

Indeed expand the path count in indicators $z_i=[i\in A]$. Each path
permutation tests at most four incidences between apices and $D$, with each
test contributing $z_i$ or $1-z_i$. Reduce repeated powers by $z_i^2=z_i$.
The coefficients are constant within each orbit of subsets because $G$
acts on the whole board fixing the exterior and apices. All terms of degree
at most three therefore cancel. A surviving term requires four distinct
neighbors in $D$ at the two apices. In particular neither apex is at an end,
neither touches the other, and no apex touches the exterior in the path.
Complementing the second row changes two leading signs, preserving their
product. This argument also works for the count of covers by any fixed number
of nonempty paths.

In particular, if $W=X\to Y$ and $X\to D\to Y$, both apices must lie
inside the consecutive run of $D$ and the apices. Thus for arbitrary
tournaments $X,Y$, including empty ones,
$$
 \Delta H=H(X)\,H(Y)\,\Delta H(D+a+b).
$$
On transitive arms this keeps all $4^{|X|+|Y|}$ input words free.

## The eleven-vertex certificate

Take $D$ on $\mathbb Z/11$ with $i\to j$ when $j-i$ lies in
$\{1,3,4,5,9\}$. The 55 maps $i\mapsto ui+v$ with $u$ a nonzero square
act by automorphisms. Use masks 31 and 79, with bit zero at vertex zero.
Thus $A=\{0,1,2,3,4\}$ and $A'=\{0,1,2,3,6\}$. The switch changes four
actual arcs. The first two levels are determined by size since the group is
transitive on directed arcs. For triples the two masks each have counts
$4,3,3$ on representatives $012,013,015$ and zero elsewhere. Their
fourth levels differ. In contrast, the [seven-vertex switch](chan-pak-two-apex-prefix-transport.md)
with reverse mask 85298 and masks 11 and 13 has distinct triples in the full
automorphism group, represented by $013$ and $015$. The three-level
argument would fail there.

**FINITE-EXACT.** With $a\to b$ and no exterior vertices the counts are

| Wins of $b$ | Before | After |
|---|---:|---:|
| Same as $a$ | 2,809,217 | 2,809,361 |
| Complement | 3,709,847 | 3,709,991 |

All four are prime to 144. The boards with transitive arms and these contacts
are strong if one requires initial letter 3 on a nonempty left arm and final
letter 0 on a nonempty right arm. Here $2u+v$ gives the win bits of $a,b$
in that order. The block contains a directed spanning cycle by steps of
one and both apices have wins and losses in it. The two extreme letters put
the remaining vertices in the same strong component.

With fixed guards 33 on the left and 00 on the right, all free letters on
both sides contribute at the ternary scale. For a lower bound take apex
order $a,b$, put the first two guards into the middle and last gaps,
and the final two into the first and middle gaps. The free sites can each
choose any gap, placing one fixed path of $D$ in the first gap in block
order. The upper bound follows by counting these three choices per ordinary
chain site and all arrangements of the fixed vertices.

There are strong examples prime to 144 at every length even without a
left arm. Use equal rows on $D$ and a right arm of $n\ge1$ zeros. The lower
height is
$$
 5{,}027{,}280\cdot 3^n-1{,}541{,}427\cdot2^n-867{,}839.
$$
To see the form, fix the apex order and the initial three gap paths inside
$D$. An unused middle or last gap cannot start on a zero. A used gap
ending at a failed test before an apex must receive a zero. All other
available gaps are unrestricted. Inclusion and exclusion on the required
gaps gives a linear combination of $3^n,2^n,1^n$ for $n\ge1$.
The counts at $1,2,3$ are $11131147,38211973,122537305$ by subset
recursion, determining the coefficients. Both heights are odd and
$1\bmod 3$.

## Returns cannot reduce the step

For arbitrary $W$ use $X$ for vertices beating $D$ and $Y$ for those losing
to it. Write $s_r$ for the number of ways to order $W$ together with $r$
identical, pairwise nonconsecutive stars, respecting all directed path
tests, with $X\to *\to Y$. Write $U_r$ for the number of covers by $r$
**unordered nonempty** directed paths on $D+a+b$.

By the three-level argument we may set the exterior to see the apices just
as it sees $D$. Then contract maximal consecutive runs in $D+a+b$ to stars.
They can be filled by an ordered cover in $r!U_r$ ways. This gives the
general formula
$$
 \Delta H=\sum_{r\ge1}s_r\,r!\,\Delta U_r.
$$
For the eleven-vertex masks the exact differences are
$(144,-312,-904,-400,-40,0,\ldots,0)$ through $r=13$. Hence
$$
 \Delta H=144s_1-624s_2-5424s_3-9600s_4-4800s_5.
$$

If $X\to Y$, only $s_1=H(X)H(Y)$ survives. Otherwise fix $y\to x$
with $y\in Y,x\in X$. We claim $s_1\le3s_2$.

* Sorted one-star paths have form $P_X*P_Y$. Inject these into two-star
  paths by cutting $P_X$ before $x$ and $P_Y$ after $y$. With prefixes
  and suffixes denoted by $L,R$, use $L_X*L_Y R_X*R_Y$. The central
  join is $y\to x$. The two pieces between the stars are recovered
  by their types $Y$ and $X$.
* Every other one-star path permits a second insertion. Ignoring the
  star, the word of types has some $Y$ before some $X$. With a virtual
  initial $X$ and final $Y$ this gives at least two transitions from
  $X$ to $Y$, and only one is occupied. Insert a star at the first
  available transition. There are at most two preimages by deleting
  one of the two stars.

Consequently $\Delta H\le -192s_2\le -192$. Equality holds for $W$
consisting just of $y\to x$, where $s_1=3,s_2=1$. Taking exterior
letters $0,1$ on $x,y$ gives the actual heights $69171101,69170909$.
Both are coprime to 192. The gcd of all gains is exactly 48 by the two
examples, yet an absolute gain of 48 never occurs.

**Reproduction.** Run
`python3 -B 04-computation/experiments/chan_pak_paley_interior.py`.
The [checker](../04-computation/experiments/chan_pak_paley_interior.py)
computes the levels, directed Hamiltonian path counts, and all thirteen
cover differences. For each subset it counts paths by last vertex. Then
it splits off the path containing the least vertex to count unordered
covers without symmetry factors.
