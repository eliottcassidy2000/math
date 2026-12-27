# The eight-choice bilayer and the 1,000 ternary addresses

**PROVED with a CITED packing bound and FINITE-EXACT residue checks.**
For the [30 permutations of ABBJJ](torus-return-digits.md#2-a-thirty-way-ternary-step),
a fixed ternary digit leaves ten orderings. Their actual adjacent
interchanges form a triangular grid. Eight choices per digit can
attain the bilayer contact bound with the marked reversal retained.
Nine and ten cannot in this grid. At three digits one particular
choice of alphabets gives 27,000 starts on **333 vertices**. The
three residues modulo $999,1000,1001$ together distinguish all 54,000
endpoints. For each fixed ternary address residue there are 1,000
starts, and at least 700 of the 5,000 prescribed contacts on their
2,000 endpoints must be lost in any simple cubic bipole packing.

## 1. Which contacts are edits?

**CITED.** Serafim Batzoglou, *The bilayer theorem for simple cubic
bipole packings*, 15 December 2026, supplied manuscript, p. 1 and
§1.1. A packing assigns each occupied lattice site a distinct adjacent
head outside the occupied set in $\mathbb Z^3$. Contacts join occupied
neighbors. The manuscript gives, for even populations, the maximum
$$
 B(2s)=5s-2c(s),\qquad c(s)=\lceil2\sqrt{s}\rceil .
$$
We use the all-packings bound only in Section 3. The direct
two-plane comparison follows by counting exposed rows and columns
as in §1.1. Appendix B identifies the Lean statement. We use the
manuscript as supplied and have not replayed its formal archive.

Call the 50-site and 136-site alphabets in the linked construction
$S$ and $L$, respectively. Write each letter as $a+mt$ in the
normalized coordinate, so $a=b/2$ in the earlier notation. The
block multiplier $Q$ is independent of its permutation and has
$v_3(Q)=1$ in either alphabet. Modulo 3 the letters $A,B,J$
act by $2,t,t+1$. After deleting the Bs the remaining word is
$J^uAJ^{2-u}$, with $u=0,1,2$, and the digit is $2+u\bmod3$.

At fixed $u$, record how many non-B letters precede each B from
left to right. This gives exactly
$$
            T=\{(a,b):0\le a\le b\le3\}.
$$
Moving by a lattice unit in $T$ is exactly the exchange of a B
with one neighboring distinct letter. Duplicate the grid at heights
0 and 1 for the two orientations of the marked tournament arc.
Each vertical contact is the actual change of two in Hamiltonian
path count. A horizontal contact reorders two return letters. It
can change multiple arcs. Both endpoints change by the same amount,
since the scale and sign agree in either order.

In $S$, interchanging AB and BA changes the midpoint by $42D$,
and interchanging BJ and JB changes it by $579\cdot42D$ in magnitude,
where $D$ is the scale immediately before the exchanged pair.
The coefficient is the actual difference
$2|a_X(1-m_Y)-a_Y(1-m_X)|$. These unequal distances are suppressed
in the lattice contact count.

The full $T$ has 12 edges. For any $s$ selected addresses duplicated
on both planes, point heads away from the other layer. With $e$
selected grid edges this realizes $s+2e$ contacts. There are at most
$2s-c(s)$ planar edges by subtracting one from each occupied row
and column in the two directional counts and using AM–GM.

| $s$ | maximum $e$ inside $T$ | contacts | $B(2s)$ |
|---:|---:|---:|---:|
| 8 | 10 | 28 | 28 |
| 9 | 11 | 31 | 33 |
| 10 | 12 | 34 | 36 |

Delete $(0,0)$ and $(3,3)$ for the eight-site choice. This leaves
a $3\times3$ square missing a corner. The deleted sites are the
only two leaves and each has a neighbor of degree three. Deleting
any other pair costs at least three edges. This proves uniqueness
of the eight-site optimum and explains the obstruction at nine.
Equivalently, omit the words beginning or ending with BB.

In a sequential digit construction with a fixed target modulo $3^j$,
the next required digit is computed from the previously chosen prefix.
Thus the eight-site restriction still gives exactly $8^j$ choices
and is optimal if every such local choice set must attain the displayed
bilayer bound. Counting omitted corners by a variable $v$ gives
$(8+2v)^j$ for all addresses in that residue. This is a local statement.
When the rest of the address is held fixed, some swaps alter later digits.

## 2. Three blocks on actual tournaments

Use the [nine-site preparation](torus-return-digits.md#5-an-unbounded-choice-before-the-plane)
at $r=0$, followed as there by MK. The resulting order is 11, with
$C=4536,D=12556$. Take the block order **LSL**. The resulting order is
$11+136+50+136=333$. For block constants $a_0,a_1,a_2$ the lower
height and its partner are
$$
 x=a_0+Q_L a_1+Q_LQ_S a_2,\qquad
 H_-=4535+25112x,\qquad H_+=H_-+2.
$$
All boards are strong by the inherited MK construction. These are
closed positive words with a common final scale.

**FINITE-EXACT.** Let $R=999\cdot1000\cdot1001=999999000$.
The factors are pairwise coprime. Since $\gcd(25112,R)=8$,
testing lower heights modulo $R$ is equivalent to testing $x$
modulo $124999875$. Enumerating the $30^3$ triples gives the
following deficits, defined as 27,000 minus the number of different
residues of the lower height.

| schedule | SSS | SSL | SLS | SLL | LSS | LSL | LLS | LLL |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| deficit | 73 | 4 | 7 | 2 | 1 | **0** | 5 | 3 |

Thus LSL is the unique one of these eight schedules with complete
separation for this preparation. All lower heights are $7\bmod8$,
all upper heights $1\bmod8$. Together their three residues therefore
recover the entire triple of words and the marked orientation. The
three two-modulus readings of lower heights, dropping $999,1000,1001$
respectively, have sizes $24039,26658,24127$. Every modulus is needed.
The three single readings have sizes $999,125,1001$ in the original
order. None of this asserts that every joint residue is attained.

**All preparation lengths.** In fact keep LSL and vary the earlier
preparation to $K^r$ followed by MK for any $r\ge0$. At order
$333+r$ the three decimal readings distinguish all 54,000 endpoints
if and only if
$$
 r\text{ even},\qquad r\not\equiv6\pmod{12},\qquad
 r\not\equiv28\pmod{36}.
$$
Indeed the coefficient of $x$ in a height is now $8d_r$ with
$d_r=3344\cdot2^r-205$. The two endpoints are always separated
modulo 8. When $d_r$ is a unit modulo $R/8$, the injectivity test
is unchanged by cancellation. Among the prime divisors of $R/8$,
only $3,13,37$ can divide $d_r$. Their respective forbidden classes
are the odd indices, $6\bmod12$ and $28\bmod36$ by reduction of
the powers of two. For 5 or 11 one term is always zero and the
other nonzero. At 7 the equation would require $2^r=-1$ modulo 7.
Conversely, reducing all 27,000 values of $8p x$ modulo $R$ for
$p=3,13,37$ gives only $26993,26952,26913$ distinct results
respectively. Any further multiplication preserves a collision.
Thus exactly 14 of the 36 preparation classes work.

**Back at $r=0$.** The first block fixes $x\bmod4$, since $4\mid Q_L$. At each digit
the six words starting with A or J have $a_0\equiv3\bmod4$ and the
four starting with B have $a_0\equiv2\bmod4$, by the letter table.
So $H_-$ is respectively $31$ or $7\bmod32$. The remaining two
ternary digits admit 100 choices after **each** first word. It follows
by CRT that every class $31\bmod32$ modulo 864 has 600 starts and
every class $7\bmod32$ has 400. The eight-site restriction splits
these counts as $5\cdot64=320$ and $3\cdot64=192$.

| $H_-\bmod864$ | starts | $\gcd(H_-,R)=1$ | $\gcd(H_-H_+,R)=1$ |
|---:|---:|---:|---:|
| 383 | 600 | 319 | 143 |
| 479 | 600 | 324 | 167 |
| 863 | 600 | 309 | 152 |

These finite sieves retain candidates. They provide no primality
test beyond the factors of $R$, and matching a target modulo $R$
leaves an integer quotient.

## 3. A uniform loss of 700 contacts

Fix any $x\bmod27$, equivalently $H_-\bmod27$ since $3\nmid25112$.
The 1,000 starts give 2,000 vertices after including the marked
orientation. Retain all marked flips and all exchanges of neighboring
distinct letters **within one block** that preserve this residue.
We ask for any injective assignment of vertices to tails in a
simple cubic bipole packing, allowing unrequested adjacencies.

An exchange in zero-based block $i$ contributes $i$ to the ternary
valuation of its difference from preceding complete blocks. The rest
of the valuation comes from the local exchange and from any earlier
letters of the same block. The absolute normalized differences before
that prefix multiplication are

| alphabet | AB | BJ | AJ |
|---|---:|---:|---:|
| S | 21 | 12159 | 45458 |
| L | 75972003549 | 68597638107 | 2317992052544 |
| valuations in S | 1 | 2 | 0 |
| valuations in L | 1 | 1 | 0 |

Only A has multiplier divisible by 3, with valuation one. A preceding
A can therefore add one only to a BJ swap. The first L has no legal
exchanges at precision 27. The middle S permits exactly the BJ swaps.
The final L permits every AB and BJ swap. AJ is never allowed.

Fix the first word, in ten ways. In the middle block $u$ is now fixed.
A BJ exchange fixes the number of Bs on either side of A. Each such
component is connected by sorting within each side. Its size $a$ and
edge count $e$ are as follows, directly by interleaving the two Bs
with $J^uAJ^{2-u}$.

| $u$ | the three $(a,e)$ |
|---:|---|
| 0 or 2 | $(1,0),(3,2),(6,6)$ |
| 1 | $(3,2),(4,4),(3,2)$ |

Within a middle component, the required last digit is constant because
each middle move preserves $x\bmod27$ with the suffix unchanged.
Hence the resulting contact graph for this component is the Cartesian
product of the middle graph, $T$, and a single edge for the marked flip.
It has $20a$ vertices and $34a+20e$ requested adjacencies.
The entire graph has 30 components and 5,000 requested contacts.

Restricting any packing to these $20a$ tails leaves their assigned
heads valid. Apply the cited bilayer theorem separately to each
component. At least $\max(0,34a+20e-B(20a))$ requested contacts
must be lost there.

| $(a,e)$ | requested | $B(20a)$ | minimum loss certified |
|---:|---:|---:|---:|
| $(1,0)$ | 34 | 36 | 0 |
| $(3,2)$ | 142 | 128 | 14 |
| $(4,4)$ | 216 | 174 | 42 |
| $(6,6)$ | 324 | 268 | 56 |

Either row for $u$ costs at least 70, so the ten first words
cost **at least 700**. Applying the packing theorem only once
would give $5000-B(2000)=128$. The stronger bound retains the
component information supplied by the ternary carries. This is
a necessary loss in the geometric representation. All tournament
edits themselves remain available.

The same obstruction holds at every depth $j\ge3$
ending in LSL with earlier blocks of either type. A single in-block
exchange has extra valuation at most three, so none in the first
$j-3$ blocks can preserve the full target. There are $10^{j-3}$
admissible prefixes. After any one, dividing the outstanding
congruence by $3^{j-3}$ and inverting the unit leaves one target
modulo 27 for LSL. Thus at least $700\cdot10^{j-3}$ of the
$5000\cdot10^{j-3}$ requested contacts must be lost, a uniform
fraction of 14 percent.

**Replay.** Run `python3 -B 04-computation/experiments/torus_bilayer.py`
and compare the [recorded output](../04-computation/experiments/torus_bilayer.txt).
The [checker](../04-computation/experiments/torus_bilayer.py) obtains
the alphabet data from the register operations, checks all eight
schedules and independently enumerates the contacts and components
for each of the 27 residue classes.
