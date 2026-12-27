# An unbounded family of level-11 returns with controlled starting heights

**Follow-up.** [New starting states and ternary digits](torus-return-digits.md)
fill the three classes missed in Section 6. That obstruction remains
valid for the preparations in this note. An unbounded family exhibits
a separate obstruction to exact equality even after the congruences
are solved.

**PROVED with FINITE-EXACT certificates.** Write $H$ for the number of
directed Hamiltonian paths. Keep the two 13-vertex boards from
[the level-11 wedge](torus-eleven-wedge.md#5-exactly-one-pair-of-heights-survives-a-return-with-gain-two)
intact as modules. The original exterior with $(s_1,s_2,s_3)=(361,294,60)$
can be extended indefinitely while retaining a difference of two at the
selected stages. The extensions give a quantitative result.

* For every fixed $\delta>0$ and all sufficiently large $X$, there are
  at least $X^{0.36}$ **distinct** starting heights $L$ in
  $[X,(1+\delta)X]$ for which a single arc reversal gives $L+2$.
  The two tournaments are strong and have $O(\log X)$ vertices.
* At least $X^{0.18}$ starts can be placed in **one** gap between
  consecutive integer squares contained in this interval.
* For a prescribed prime $p\ge5$ and $N=p$ or $7p$, either endpoint
  can be prescribed modulo $7^c p^d$. With the larger list of preparations
  one endpoint can equal $N$ modulo $288(7p)^k$ for **every** $k$.
  The normalized height admits binary and ternary digits,
  with at most one ternary digit used in the modulus-288 construction. The quantitative statements hold together under
  the size condition in Section 5.
* Even without a size condition, the two integer equations for $N$
  and the unit step have linearly many solutions for large $N$ coprime
  to six, with an explicit interval for their remaining parameter.
  Realizing one of these specific triples by an exterior is **OPEN**.

The third and fourth assertions do not give $H=N$. Even the enlarged
family misses some residue classes of the raw height. See Section 6
for the precise limitation concerning
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. The exact integer question

Number the eleven rotations from 0. Use $i\to j$ for $j-i$ a nonzero
square modulo 11 and reverse $0\to1$. Add $x,y$ with loss masks
238 and 882 on these rotations, bit zero first. Use $y\to x$ on the
minus board and $x\to y$ on the plus board. Vertices in the exterior
$X_0$ beat the module and those in $Y_0$ lose to it. Contract each
maximal visit to one star. Write $s_r$ for the number of exterior orders
including $r$ such nonconsecutive stars, with all required arrows.
The inherited wedge uses commuting $z_i=e_i\wedge f_i$, with $z_i^2=0$.
If $U$ counts directed paths including the empty path, the top
coefficient of $(U-1)^r$ counts fillings of those visits in their
given order. Here all constructions have at most three visits.

| visits $r$ | minus fillings | plus fillings | half difference |
|---:|---:|---:|---:|
| 1 | 2834747 | 2834749 | 1 |
| 2 | 61596018 | 61596138 | 60 |
| 3 | 618485178 | 618484578 | −300 |

Thus $H_-$ is the dot product with the first count column, and
$$
 \eta=(H_+-H_-)/2=s_1+60s_2-300s_3.
$$
The input $361+60(294)-300(60)=1$ has $H_-=56241683639$.
The [positive minor formula](torus-star-minors.md) resolves its two
sides as $14401-14400$. It also gives $2\mid s_3$. A return requires
$s_1\le3s_2$ by the [two-star injection](chan-pak-paley-interior.md#returns-cannot-reduce-the-step).
The new question is whether the height and gain admit one common
physical extension.

**PROVED, arithmetic relaxation.** For a target $N$ coprime to six take
$\eta\in\{1,-1\}$ so $N\equiv2834747\eta\bmod6$. To get $H_-=N$,
substitute
$$
 s_3=2t,\qquad s_2=10t-k,\qquad s_1=\eta+60k.
$$
The remaining equation is
$$
 A t+B k=Z,\qquad
 (A,B)=(308821756,18081467),\quad Z=(N-2834747\eta)/6.       \tag{1}
$$
Indeed $2(618485178+5\cdot61596018)=6A$ and
$60\cdot2834747-61596018=6B$. The coefficients are coprime.
All integer $k$ satisfying
$$
 k\equiv B^{-1}Z\bmod A,\quad
 [\eta=-1]\le k\le\frac{30Z-\eta A}{63A+30B}
$$
give integer solutions with $s_1>0,\ s_1\le3s_2$ and
$s_2\ge s_3>0$ for large $N$. Conversely these constraints force the
displayed progression and bounds. Its size is
$30Z/(A(63A+30B))+O(1)$. This gives exact candidate triples for every
large $p$ and $7p$. The extra requirement is that the $s_r$ count
actual exterior orders.

## 2. What a rooted extension must remember

Use the [moving root construction](../05-knowledge/results/chanpak_moving_root_and_module_interfaces_20261128/README.md)
with root $r\in Y_0$. Its four registers are
$h=H$, $e$ the number ending at $r$, $u$ the count with the arc
entering $r$ unrestricted, and $g=H(T-r)$. Equivalently $u$ counts
ordered two-path covers with a possibly empty first part and a second
part starting at $r$.

Append a nonempty board $B$. All older vertices beat it except that
the sites in $W\subseteq B$ beat $r$. Keep $r$. Use $a$ for $H(B)$,
$s,z$ for its path counts starting and ending in $W$, and $f$ for
the ordered two-path covers allowing empties. Of the latter let $v$
count a first part ending in $W$, $q$ a second part starting in $W$,
and $d$ both events. A specified endpoint requires a nonempty part.
Then
$$
 (h',e',u',g')=(ah-se+vu-dg,\ zg,\ fu-qg,\ ag).             \tag{2}
$$
Paths with the old vertices first lose $se$ choices at the join.
Every other path returns once from $B$ into $r$. Cutting there gives
$vu$ choices, except when the old suffix consists only of $r$ and
the remaining $B$ part starts in $W$. Exactly $dg$ choices fail.
Freeing entry to $r$ allows the first new run to be empty or to end
anywhere. The same exit check now removes $qg$. Ending at $r$ forces
all other old vertices before $B$, and deletion is an ordinal sum.

For a singleton the three edits are as follows. The last moves the
root to the new site.

| edit | new site beats | new registers |
|---|---|---|
| P | nobody | $(h,0,2u,g)$ |
| K | $r$ | $(h-e+u,g,2u-g,g)$ |
| M | $r$ | $(h-e+u,h-e,h+u,h)$ |

For M, finishing at the new site requires an old path not ending at
$r$. When the new entry is free the new site can be last, or can
return directly to $r$. These give $h+u$.

These operations leave the module untouched. Every added site lies
in $Y_0$ and sends no return into $X_0$. Each interval between stars
needs a different $X_0$ vertex reached from $Y_0$. In the examples
only two such targets are possible. This holds also when the edge
entering a root in $Y_0$ is free. Each register is a sum with the
same three filling weights, and (2) applies to each star count
separately. In particular, it applies to the **signed half differences**
between the plus and minus registers.

**Failure control.** Vanishing half difference in $u$ cancels the
$vu$ term, even when $v$ is large. A chain with two marked sites also
charges $dg$. The outmasks $(70,108,120,113,99,65,0)$ with $(Y_0,r)=(117,5)$
and preparation PMMPKPPKM give signed registers $(-1,-56,0,-55)$.
This prepared seed survives $P^jK$ for every $j\ge1$, giving
$H_-=6422660367661+6495795403728\cdot2^j$. It fails already at
$PKK$, with half difference $109$. Hence arbitrary return bits cannot
be read as a free binary integer using that zero alone.

Before appending the chain, the lower endpoint
$p=6422660367659$ is prime. Its partner is also realized exactly by
the [rooted join and binary addresses](torus-eleven-wedge.md#6-both-prescribed-lanes-on-the-finite-examples),
$$
 7p=1284353\cdot8097391+2\cdot1780451\cdot9705045.
$$
The two odd addresses are $1780451,9705045$. This is a separate
strong tournament at $7p$.

## 3. Closing the gain equation under iteration

**FINITE-EXACT seeds.** Read words chronologically from the left.
Exterior outmasks describe only the arcs between exterior vertices.
The third column gives the mask of $Y_0$ and the root index.

| seed | exterior outmasks | $(Y_0,r)$ | preparation |
|---|---|---|---|
| 0 | 22,92,24,113,96,71,5 | $(124,5)$ | KPKPKPPPKPKMMMPPKKKPPMMPKKPKMPMPPKMMPM |
| 1 | 14,124,88,112,33,69,17 | $(116,5)$ | PKMPMPKKKPM |

The targets of returns are contained in $\{0,1\}$ and $\{0,3\}$
respectively. For seed 0 the initial star counts in registers
$(h,e,u,g)$ are $(361,33,583,55)$, $(294,18,428,26)$ and
$(60,0,84,0)$ at successive levels. The signed state
$(1,1113,1063,1615)$ becomes **$(-1,-3,-1,-3)$**. The new height
row itself is
$$
 (17499038625839,13149639648556,2688258058464).
$$
Both preparations give minus registers $(h,g,h,g)$ and plus registers
$(h-2,g-6,h-2,g-6)$. Write $D=3h-g$, identical on the two boards.
Here $0<g\le h$ follows from $e=g$, $e\le h$ and Rédei.

| seed | $h$ | $g$ | $D$ |
|---:|---:|---:|---:|
| 0 | 2522218551532491724333 | 729144024081667495431 | 6837511630515807677568 |
| 1 | 47792734567045 | 15400922240199 | 127977281460936 |

**PROVED propagation.** A word returning the plane $(h,g,h,g)$ to
itself and sending $(1,3,1,3)$ to $\epsilon(1,3,1,3)$,
$\epsilon=\pm1$, acts in coordinates $(h,D)$ by
$$
                 (h,D)\longmapsto(\epsilon h+bD,\ mD).       \tag{3}
$$
This follows by checking the two basis vectors $(1,3,1,3)$ and
$(0,-1,0,-1)$. Thus every concatenation preserves $|\eta|=1$ and
the midpoint $C$ of the two heights obeys the same rule as $h$.
In particular the lower height is $C-1$ and the upper $C+1$ even
when a word reverses their order.

Two positive examples already show the effect. Write A and B in the
prose for entire words, distinct from the individual symbols in the raw files. The symbol j uses
(2) with outmasks $(2,12,9,1)$ and mask $9$. Its seven counts
$(a,s,v,d,z,f,q)$ are $(5,2,16,4,3,32,11)$.

| word | $\epsilon$ | $b$ | $m$ |
|---|---:|---:|---:|
| A = jMK | 1 | 28 | 78 |
| B = PKPKKMK | 1 | 30 | 82 |

They give a literal $42D$ separation between the starting heights
of AB and BA, at identical final $D$. The prepared boards are strong
by direct reachability after contraction. All subsequent words used
here end MK. Every added vertex is reached from an older nonroot.
A moved root beats its predecessor and so reaches the old board.
Every earlier new vertex except that last moved root beats the last
K site, which beats the moved root. Thus strong connectivity persists.
## 4. Binary choices and a ternary correction

Fix $p\ge5$ prime, $M=7^c p^d$ and $R=2^i3^j M$, allowing any
nonnegative exponents. For each seed separately let $C_0,D_0$
denote its initial midpoint and scale **after** preparation.

**PROVED.** For every $z\bmod R$ a positive-total-sign word realizes
$$
                 C=C_0+2D_0 x,\qquad x\equiv z\bmod R.        \tag{4}
$$
It can be built in $O(1+i+j+\log(2M)\log(2+\log M))$ sites. More strongly, reserve
a variable prefix of this length. For given $z$ its total scale is fixed before a
tail of positive sign is specified, and the choice inside that prefix
can meet (4) for **any** such tail starting with an even $b$.
The empty tail also works.

For a letter in (3) write $F(t)=\epsilon b/2+\epsilon m t$.
For a word $w$ of total sign $s_w$, the value $F_w(0)$ is
$(s_w C_w-C_0)/(2D_0)$, with the first letter acting **outermost**
in the composition. Since every scale below is even, $F_w(0)$ is an
integer whenever the first $b$ is even. Work backward from the desired
integer. The following small tables are checked by evaluating (2)
and the moving-root edits on the two basis vectors. Each entry is
$(\epsilon,b,m)$. The [checker](../04-computation/experiments/torus_return_heights.py)
gives the exact words in BINARY and TERNARY, and the endpoint masks
for U, V and W in BOARDS.

| base | digit | choice one | choice two |
|---:|---:|---|---|
| 2 | 0 | $(+,6204,16826)$ | $(+,81152,219922)$ |
| 2 | 1 | $(+,30,82)$ | $(+,6114,16574)$ |
| 3 | 0 | $(+,1469100,3946728)$ | $(-,2539726884,6904361760)$ |
| 3 | 1 | $(+,50006,135456)$ | $(-,1908292,5188296)$ |
| 3 | 2 | $(-,57800,157470)$ | $(-,86650460,238661616)$ |

First read the $i$ binary digits. Choose the row with
$\epsilon b/2$ equal to the target modulo 2. Each $m$ has valuation
one at 2 and is a unit at 3 and 7. At least one choice in the row
is a unit at $p$. Subtract $\epsilon b/2$, divide the target and
modulus by 2 and invert $\epsilon m/2$ modulo the new modulus.
Next use the three ternary rows exactly the same way. Here
$v_3(m)=1$, both scales are units at 7 and one is a unit at $p$.
The even factors of $m$ now do no harm. At the end, if the sign
is negative, append a negative digit-2 ternary word with scale a
unit at $p$, adjusting the outstanding target modulo $M$ by its inverse
affine map. All these choices are independent of the tail. They fix
(4) on the binary and ternary components and leave one target modulo $M$.

**The remaining primes.** Take four positive words in the order
SWAPS in the checker. Their $(b,m)$ are $(30,82)$, $(2198,5976)$,
$(50006,135456)$ and $(189782,513368)$. For a pair with data $(b,m)$
and $(b',m')$, swapping their order changes the constant of the
composed $F$ by
$$
           \lambda=\big(b(1-m')+b'(m-1)\big)/2
$$
at fixed scale $Q=mm'$. For the zero-based pairs $(0,1),(1,2),(0,3)$
the three values are $-606,527880,-14334$. None of the three $Q\lambda$
is divisible by 7. Their gcd has no prime divisor above 3. Hence for
**each** $p$ there is one pair with $Q\lambda$ a unit modulo $M$.

Use $k$ copies of this pair, with independent binary swaps. Against
any fixed tail, the possible changes are
$\lambda\sum_{\ell=0}^{k-1}\omega_\ell Q^\ell$, $\omega_\ell=0,1$,
all with multiplier $Q^k$. For $M=1$ nothing is required. For $M>1$
take any nontrivial Fourier frequency $a\bmod M$. Use a carry count to save a logarithm.
Put $l=\lceil\log_Q M\rceil$ and use centered representatives
$u_i\in[-1/2,1/2)$ of $a\lambda Q^i/M$. The $l$ integer carries
$c_i=Qu_i-u_{i+1}$ determine the frequency $a\bmod M$. Indeed equal
carry words give initial values differing by less than $Q^{-l}\le1/M$.
The all-zero word therefore belongs only to frequency zero.

For independent fair swaps the absolute Fourier coefficient of one
block is $F(a)=\prod_{i<l}|\cos(\pi u_i)|$. Each nonzero carry forces
$|u_i|\ge1/(2Q)$, giving a factor at most
$\theta=\cos(\pi/(2Q))<1$. Each carry has at most $Q+2$ choices since
$|c_i|\le(Q+1)/2$. Counting the nonzero positions in the word gives
$$
    \sum_{a\ne0} F(a)^B\le (1+(Q+2)\theta^B)^l-1.
$$
For $B$ successive blocks the sum of nontrivial Fourier magnitudes
is $\sum_{a\ne0}\prod_{j<B}F(aQ^{jl})$. By Hölder and the unit
permutations $a\mapsto aQ^{jl}$ this is at most the displayed bound.
Taking $B=O(1+\log l)$ makes it less than one. Fourier inversion
gives strictly positive probability at **each** residue. The length
is $k=l B$. The constants can be large, but there are just three
possible $Q$. This proves the prefix assertion.

**Transfer to ordinary heights.** Both $D_0$ are units at seven and
their gcd is 24. Choose the seed with $p\nmid D_0$.
Then $2D_0$ is a unit modulo $M$, so in (4) either $C-1$ or $C+1$
can be given any prescribed residue there. For example one can prescribe
$p$ for the first construction and $7p$ for a second, simultaneously
with arbitrary binary and ternary residues of their respective $x$.

**Removing the first obstruction on actual heights.** The two preceding
seeds have lower height $11\bmod24$. Their midpoint is $4\bmod8$,
and the invariant $D$ is divisible by 8. Even a negative sign in
(3) keeps the midpoint $4\bmod8$. They can never give lower residues
1, 5 or 7 modulo eight.

The following extra preparations repair this. The [exact replay](../04-computation/experiments/torus_return_heights.txt)
gives every root, word and scale, with complete exterior masks in TAG
in the checker. They all have two vertices in $X_0$. After preparation
the state is on the same plane and the signed vector is
$\pm(1,3,1,3)$.

| lower mod 8 | initial lower heights after preparation | gcd of the two scales |
|---:|---|---:|
| 1 | 1708615779494201, 2481222829773713 | 288 |
| 3 | seeds 0 and 1 of Section 3 | 24 |
| 5 | 5660510775691157, 881809610251027565 | 384 |
| 7 | 272192579090615, 61963255035409991 | 96 |

Each lower value is $5\bmod6$ and every $D$ is divisible by 24 and
prime to 7. For each row at least one scale is a unit at $p\ge5$.
Positive-total-sign words in (4) preserve the chosen lower class
modulo 24. Hence for **every** $N$ coprime to six there is a choice
of row and endpoint matching $N\bmod24$. Choose the lower endpoint
for $N\equiv5\bmod6$ and the upper for $N\equiv1\bmod6$. Solve
for $x$ modulo $M$ and combine with the desired binary and ternary
digits by the Chinese remainder theorem. This gives $N\bmod 24M$
on the selected endpoint while the other remains exactly two away.
For $N=p$ or $7p$ one may take $M=(7p)^k$ for arbitrary $k$.

If $p=3$, the prime height 3 is a triangle and 21 is excluded.
For $p=7$, the lone prime is excluded and 49 has its own realization
in [THM-4094, two prime lanes](../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md).

### Simultaneous control modulo 288 and the target prime powers

**PROVED with FINITE-EXACT seeds.** For any $p\ge5$ prime and
$M=7^c p^d$, any $N$ coprime to six can be prescribed modulo
$288M$ on one endpoint. The other differs by two, the lower endpoint
always being $5\bmod6$. This includes $N=p$ or $7p$ and
$M=(7p)^k$ for arbitrary $k$. Some low digits of $x$ are now specified
by the desired endpoint.

The preceding eight preparations miss two classes modulo 48 under
all integer linear extensions retaining the gain, as shown in Section 6.
To pass that obstruction, use the [list of 75 preparations](../04-computation/experiments/torus_return_starts.txt).
Each line gives a $Y_0$ mask, the exterior root, the preparation
word, then the exterior outmasks. The smaller shore has size two.
In the one case with only two **outgoing neighbors of the module**,
new sites never return to $X_0$, so still only two distinct sources
of $Y_0\to X_0$ arcs are available. The same three-weight calculation
therefore works throughout. These preparations were selected by
propagating the signed registers, retaining small signed entries to
search for returns to $\pm(1,3,1,3)$, then looking at both actual
height and scale. Only the listed witnesses are needed.

For each $a=5,11,\ldots,287$, the checker supplies two zero-based
indices with lower values $L_0$ and scales $D_0$ satisfying
$$
 48\mid D_0,\qquad 7\nmid D_0,\qquad
 L_0+2D_0 t\equiv a\pmod {288}\quad\text{for some }t=0,1,2 .
$$
Within the pair the gcd of the two scales has no prime divisor above
three. Choose $a=N\bmod288$ if $N\equiv5\bmod6$ and
$a=N-2\bmod288$ otherwise. Select the index with $p\nmid D_0$.
Since $288\mid 6D_0$, imposing $x\equiv t\bmod3$ preserves the chosen
lower class. Simultaneously solve
$L_0+2D_0x\equiv N-[N\equiv1\bmod6]\,2\bmod M$.
Apply (4) with $R=3M$. This argument needs two alternatives per
class to guarantee a scale prime to the **prescribed** prime.

The function `target_example` constructs a word for a requested $p$ or
$7p$ at modulus $288(7p)^k$. It stores one suffix per residue and
prepends each of the two possible swap orders. Its memory grows
with $(7p)^k$. The [recorded examples](../04-computation/experiments/torus_return_heights.txt)
include $p=23,41,61,83,101,383,479,863$, both targets, and $k=1$.
For $23$ the resulting endpoint has 60 decimal digits. This illustrates
the size of the gap between prescribing a residue and prescribing an
integer.

## 5. Counting distinct heights and placing their scale

**PROVED.** The first two bounds in the introduction hold even imposing
(4) with arbitrary $z$, uniformly along any sequence with
$$
                      i+j+\log(2M)\log(2+\log M)=o(\log X).
$$
Thus the growing residue range and the height window are simultaneous.
The threshold for $X$ depends on the rate in this little-oh condition.

**Separation.** Put $y=C/D$. It is in $[1/3,1/2]$ because each height
on the plane has $0<g\le h$ and the two scales agree. Under (3)
$$
                      y\longmapsto (b+\epsilon y)/m.
$$
For the [154 words](../04-computation/experiments/torus_return_words.txt)
the 154 images of this interval are strictly disjoint and contained in
its interior. The certificate checks all pairs by cross multiplication.
The last letter is therefore recovered from the ratio, and one can
undo it to recover all the preceding letters at a fixed length.
This argument distinguishes heights whenever the scale is fixed,
even when the incoming prefix depends on the word.

To reproduce the alphabet, the symbols a through p append
$(2,12,9,1)$ with mask equal to the zero-based alphabetical index.
The raw letters A through D append the directed triangle $(2,4,1)$ with masks
$0,1,3,7$. K, M, P have the meanings above. One way to find words
is to propagate two basis vectors, retaining candidates that return
the plane and its signed line. Order by scale and retain disjoint
intervals. The proof uses the supplied finite list, with no assertion
that this search is exhaustive or optimal.

**Multiplicity.** The integer lower sum
$$
         \sum_{\text{letters }a}\lfloor10^9m_a^{-9/25}\rfloor
                       =1003866409>10^9
$$
is certified by 25th powers. Therefore for some $\sigma>0.36$,
$\sum m_a^{-\sigma}=1$. With probabilities $p_a=m_a^{-\sigma}$,
the entropy $-\sum p_a\log p_a$ is $\sigma\sum p_a\log m_a$.
Take a sufficiently long fixed multiset whose proportions approximate
these probabilities, with every multiplicity even. By the multinomial
formula and Stirling's estimate, its $J$ distinct permutations at
common multiplier $G$ satisfy $\log J/\log G=\gamma>0.36$.
All have positive total sign. This is the only entropy computation
needed. It counts actual choices after removing collisions of heights.

**Placing the window.** Reserve the prefix of Section 4 at the fixed
multiplier $D_*/D_0=X^{o(1)}$ and start its tail with one fixed A
(scale 78, even $b$). Put $k$ successive multisets after A. They
give $J^k$ words at scale $D_1=78 D_*G^k$. Follow by a common
sequence of A and B. There are two useful choices of $k$.

* Take $k$ maximal with $D_1\le X/\log X$. Then
  $J^k=X^{\gamma-o(1)}$.
* Take $k$ maximal with $D_1\le\sqrt X$. Then
  $J^k=X^{\gamma/2-o(1)}$.

In each case the remaining scale factor required tends to infinity.
End with a fixed sufficiently long string of A to put $y$ uniformly
as close to $28/77$ as needed. Before that string, common powers
of A and B place the final scale in any fixed relative window around
$X(1+\delta/2)/(28/77)$. Indeed $\log 82/\log 78$ is irrational by
prime factorization. For any fixed accuracy a finite initial segment
of multiples of $\log82$ is a net modulo $\log78$ (pigeonhole a
nonzero small rotation and take its successive multiples). Then use
a nonnegative power of 78 to reach the requested logarithmic height.
Use enough accuracy to keep a fixed positive relative margin at both
ends of the original interval.

Now choose the reserved swaps **after** each tail is known. This
preserves every scale. Equality of final lower heights would imply
equality of ratios, and undoing the common ending and the $k$
multisets recovers their exact word. Thus the multiplicities above
are of distinct starting heights. The words have $O(\log X)$ sites.

In the second case the common ending sends $C$ to $C+b'D_1$ for
some common integer $b'$. The final starts have spread at most
$D_1/6\le\sqrt X/6$. They meet at most two consecutive square gaps,
plus at most one square itself. Even discarding starts within two
of a square removes only boundedly many. A single open square gap
therefore contains at least $X^{0.18}$ entire pairs for large $X$.
The fixed relative margin puts this gap inside the requested interval.
This is an existence result for a selected gap. It gives no assertion
about primes in every square gap.

The [staircase](torus-fruit-collatz.md) has slope $1/h$ on
$[h,2h]$, $h=4^j$. In the root variable $r$ a doubling interval has
logarithmic width $\log2$, whereas $[r^2,(r+1)^2]$ has width
$2\log(1+1/r)\sim2/r$. On a ramp $1/h$ and $1/r$ are comparable.
The common ending above realizes that reciprocal precision by
leaving only $O(\sqrt X)$ variation at scale $X$. This accounts for
the halving of the exponent in the second bound.

## 6. Exact examples, the Jacobi switches and the remaining quotient

**FINITE-EXACT.** The word indices below start at zero in the list
of 154. Both pairs differ by the single module arc. The checker gives
recursive primality certificates. For each prime candidate $q$ a unit
has order $q-1$ by checking the prime divisors of $q-1$, which forces
primality. Small leaves are checked by trial division.

| seed | indices | order | lower prime | upper prime |
|---|---|---:|---:|---:|
| 0 | 5,36 | 96 | 190620342330167370072250673174099 | 190620342330167370072250673174101 |
| 1 | 0,50 | 61 | 22734221067132741656507 | 22734221067132741656509 |

**A literal switch for the factorial series.** Use the
[period-12 Jacobi model](torus-jacobi-tower.md) conditionally on that
choice of triples. At each odd $n\ge5$, let its two four-vertex switch
bits be $a_n,b_n$. Choose AB if $a_nb_n=1$ and BA otherwise. Write
$L_n$ for the lower height after this choice from a fixed seed and
$L_{BA}$ for its BA value. Then the ordered triple count is
$$
 r_n=a_nb_n=\frac{L_n-L_{BA}}{42D_0}.
$$
The two words have the same scale and retain the same unit step.
Consequently for $K$ of Poisson law with mean $\pi$ the constant is
$$
 \rho=\frac{4}{42D_0}\,
 \mathbb E\!\left[(L_{K+2}-L_{BA})\mathbf1_{K\ge3,\ K\ {\rm odd}}\right],
$$
where $L_n=L_{BA}$ outside the specified indices. This is an explicit
encoding of the ternary Jacobi test by a choice of order. The order
is selected externally and cannot establish primality of an endpoint.

**PROVED obstruction for the first eight preparations.** These
remove the obstruction modulo eight. They still miss two classes
modulo 48, even
if we allow **every** common integer linear readout of the four
registers that retains the step. On the plane, every such readout is
$\alpha h+\beta g=(\alpha+3\beta)h-\beta D_0$. The step condition
forces $\alpha+3\beta=\pm1$. The new endpoints must therefore lie
in $\pm C_0\pm1\bmod D_0$. The pairs
$(C_0\bmod48,D_0\bmod48)$ of the eight seeds, listing the two
originals first and then the rows 1, 5, 7, are
$$
 (12,0),(36,24),(42,0),(18,0),(6,0),(30,0),(24,0),(24,0).
$$
No resulting endpoint is $1$ or $-1\bmod48$. For instance
the prime 47 cannot be hit from these eight states. All common integer
linear readouts together occupy exactly the other fourteen classes
coprime to six modulo 48, as an arithmetic statement allowing arbitrary
integer coefficients. The obstruction applies to this choice of
prepared seeds and register reads. It says nothing against a tournament
obtained in some other way.

**PROVED obstruction after enlarging the list.** Include the
75 preparations from Section 4. The previous two missing classes
are now covered modulo 48 by actual tournaments. To test the
next ternary digit, consider a desired lower value $l\equiv5\bmod6$.
The test for a common integer linear readout with unit step is exactly
$$
 \gcd(D_0,864)\mid l+1-\epsilon C_0
 \quad\text{for some preparation and some }\epsilon=\pm1 .
$$
Necessity follows from the preceding plane calculation. Conversely
solve for $\beta$ in $\epsilon C_0-\beta D_0\equiv l+1\bmod864$
and set $\alpha=\epsilon-3\beta$. This is sufficiency for the
unrestricted integer row only. Across the whole list the missing
lower classes are **383, 479 and 863 modulo 864**. Each of the
three representatives is prime. Equivalently, the missing midpoints
are $0,\pm384\bmod864$. All are multiples of 96. On division
by 96 the missed ternary readings are $0,\pm4\bmod9$.
This is one concrete place to search for different starting data. For example one can
prescribe 383 modulo $288(7\cdot383)^k$ for any $k$, yet no endpoint
from these prepared states and linear extensions preserving the
step can equal 383. Further progress along this route needs new
preparations or operations that use more information than these
four registers.

**OPEN.** Even on compatible classes, matching $N$ modulo a large $M$ leaves
$H=N+eM$. The range proved here does not allow $M$ comparable with
$X$ at $X\asymp N$. The [local support versus height distinction](../00-navigation/META-PATTERNS.md#separate-local-support-from-bounded-height-coverage)
is essential. An alternative sufficient step would be to prove that at least
one member of the explicit progression in (1) is an actual star
triple. Neither argument yet forces $e=0$ for an arbitrary target.

**Replay.** Run `python3 -B 04-computation/experiments/torus_return_heights.py`
from the root. The [output](../04-computation/experiments/torus_return_heights.txt)
includes all seed vectors, the two digit tables, the integer entropy
bound, the prime pairs and the exact sevenfold example. The checker
uses independent ordinary path counts on small grafts, direct gap
enumeration on the initial exteriors and squarefree multiplication
on the two modules. A second check on every starting board repeats
the calculation with $k=1,2,3,4$ labelled nonadjacent star copies,
by subset recursion divided by $k!$. All four registers must vanish
at the fourth level. The bit convention is source row first throughout.
