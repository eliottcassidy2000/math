# From the paid seam to tied threes on the actual winner

**PROVED using the linked prime inputs.** At a hypothetical late
first failure of type \(6\to4\to3\to2\), odd payments beside the
terminal strip lead to genuine equal-height comparisons on the
selected three. Two different arguments track the transfer.

* There are \(\gg\log^* N\) positive paths from paid seam
  comparisons to the selected winner. They can join each other.
  The number of starts equals the number of distinct contacts plus
  the number of mergers. Each contact leads to an actual tie with
  the three. Each merger requires a genuine split or a paid
  comparison. There are at least **4,094** starts from
  \(N\ge268,992,510\).
* Even after cancellation, \(\gg\log^* N\) different blocks
  of turns on that three are necessary to reproduce its seam
  parities. This holds at **every fixed dyadic spacing**, using
  only the driver dates one before a multiple of that spacing.
  Each such turn dodges a real tie. The turns themselves must
  include arbitrarily many ties on each side.

The paths use both horizontal comparisons and downward steps.
They need not follow larger parents. The ties occur on the **rejected**
side. This leaves the exclusion
of the actual prime branch **OPEN**.

## The strip and a forced meeting

As in [the seam ledger](gilbreath-seam-payments.md), take the
successive odd primes \(q_i\) starting at three, half-gaps \(g_i\),
absolute differences \(A(t,i)=(D^tg)_i\), and first nonbinary wall
time \(N\). Let \(u\) be the first row of the three on the actual
larger-parent path. The last earlier wall one is at \(s\), with
row \(s\) equal to \((1^p,3)\), \(p=N-s\). From row \(u\)
through \(s\), all entries from column \(p\) on are multiples
of three. Put
\[
 m_t=A(t,p-1),\quad d_t=A(t,p),\quad e_t=d_t\bmod2,
 \quad A(t,x_t)=3
\]
where \(x_t\) is the selected position. The marker \(m_t\)
is nonzero modulo three and \(m_s=1\). The positions \(x_t\)
stay fixed or decrease by one, ending at \(p\).

Take a maximal run of odd drivers in \([u,s]\) followed by an even
one through row \(s\).
Throughout that run \(x_t>p\), since once the winner reaches
\(p\) the driver stays three. If at some date in the run \(m_t\)
is odd, start a path at \((t,p)\) for one such date. The comparison
with \(m_t\) pays oddly into a **positive even** child. At least
one of each two consecutive completed runs qualifies. Indeed the
marker parity toggles exactly on odd drivers. A run of length at
least two qualifies by itself, and a disqualified singleton leaves
the marker odd until the next run.

**PROVED for integer strips.** At an odd cell \((t,i)\) with
\(p\le i<x_t\) go to the unique odd member of
\[
                   (t,i+1),\qquad(t+1,i).
\]
This follows from the Rule 90 parity relation. The path stays within
\(i\le x_t\) at its current date. If the selected step moves
left, the site immediately to its left was zero, so the odd path
cannot enter the selected path by a time step. Both coordinates
are nondecreasing and their sum increases by one. Hence there is
a first meeting and it is horizontal, from \((t,i-1)\) to
\((t,i)\) with \(i=x_t>p\).

Write \(A(t,i-1)=3v\), with \(v\) odd and positive. The winner
must stay put on its next step. Until it next moves left this
opponent updates by \(v\mapsto|v-1|\). It must become zero to
permit that left move, which is required since \(i>p\).
Consequently the opponent **ties the actual three at row
\(t+v-1\)**. It then cancels to zero. If \(v>1\) the first
contact is already a genuine payment of three into a positive
cell by a larger rival. For \(v=1\) the contact itself is the
tie. This uses the integer [counter on the rejected side](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-TIE-DODGES.md).

## Exact accounting when the paths join

In the union of these paths each start has indegree zero.
An earlier run must leave column \(p\) before reaching the next run
and cannot return. Each meeting has indegree one and outdegree
zero. All other visited sites have outdegree one and indegree
one or two. Counting edges proves
\[
      \#\text{starts}=\#\text{distinct meetings}
                       +\#\text{indegree-two sites}.             \tag{1}
\]
At a merger \((t,i)\) both \((t-1,i)\) and \((t,i-1)\)
are odd. The triple at \(t-1\) centered on \(i\) therefore
has parities even, odd, even. Both adjacent differences are odd.
If the two even entries are zero the center has two free children,
a split. Otherwise one adjacent comparison pays at least three
into a positive child. Select the left such comparison when
there are two. These selected comparisons are distinct because
the odd center is specified by the comparison. They cannot be
meeting comparisons, which have two odd parents.

Thus (1) counts **distinct** events when immediate ties, larger
rivals paying at first contact, splits and merger payments are
counted separately. Later ties from different larger rivals
may coincide. Each transport path may also contain other payments.
If every comparison traversed by a path either ties or has a
zero parent, every odd cell on that path has height three, by
working back from the meeting. A larger odd driver cannot reach
the winner in this manner without a positive payment into a
nonzero child somewhere along the way.

For the numerical bound use
[the uniform entrance rank theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ALL-ENTRANCES.md)
with the free four from row one. The table of \(e_t\) for
\(u\le t<s\), arranged by quotient and residue of \(t+1\)
at width 16,384, has rank at least 16,381. Constant rows span
at most one dimension, and at most two rows are partial.
This leaves at least 16,378 changes inside complete rows.
As \(e_s=1\), there are at least 8,189 completed odd runs
and at least 4,094 qualifying runs.

For the asymptotic bound apply
[the valuation argument](gilbreath-seam-valuations.md) with
origin \(p+1\) instead of \(p\). Its Newton coefficients of orders
\(u<j\le s\) are \(e_{j-1}+e_j\) modulo two. The argument
applies unchanged, since the core translation in its formula (3)
allows negative arguments by formal Vandermonde. The artificial
top order \(s+1\) is again discarded. Hence there are
\(\gg\log^* N\) changes with \(j\) divisible by any chosen
fixed power of two \(R\). Within five successive selected changes
there are at least two consecutive complete odd runs, hence one
start. Using disjoint groups of five gives starts separated by
at least \(R\).

## The exact transfer from the actual turns

Let \(f_i=(q_i-1)/2\bmod2\), and use
\(P_j(z)=\binom zj\bmod2\) on integers, zero for \(j<0\).
Let \(\Delta=1+S\) denote adjacent XOR.
For \(u<D<s\) mark a turn if the step entering row \(D\)
and the following step are different. Put \(\ell_D=x_D-p\),
the number of left moves still to come up to row \(s\).
Include \(D=s\) if its last free step differs from the step
paying one. For all \(u<j\le s\),
\[
 \boxed{\displaystyle
 e_{j-1}=\bigoplus_{\substack{D\ge j\\D\text{ marked}}}
           [(D-j)\mathbin{\&}\ell_D=0].}                         \tag{2}
\]
Here \(\&\) denotes bitwise AND. Each internal marked turn
dodges a literal three on row \(D-1\), since the skipped side
on the following step has become zero by comparing that neighbor
with the selected three.

For clarity, apply the [delayed interpolation formula](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-TURN-RANK.md)
to the full wall winner. Its final step is left, so there is
no reflection of the prime labels. In the expansion of \(f_i\)
the order-\(D\) term is a bit times \(P_D(x_D+D-i)\).
The bit reads the skipped parent on a straight pair of steps
and the retained one on a turn. Thus for \(u<D\le s\) it is
the indicator above. At \(s+1\) both parents are odd, giving
\(P_{s+1}(N-i)\). Higher orders vanish. Apply \(\Delta^j\)
at \(p\). The top term gives \(P_{s+1-j}(s-j)=0\), and each
remaining term gives \(P_{D-j}(D-j+\ell_D)\). The no-carry
test is (2).

## An arbitrary shorter reconstruction must still use many terms

Fix dyadic \(R\). Even allowing **arbitrary** translates,
suppose the actual readings at \(u<j\le s,\ R\mid j\) satisfy
\[
 e_{j-1}=\bigoplus_{k=1}^K
           P_{D_k-j}(v_k-p-j),\qquad
            0\le D_k\le s,\quad v_k\in\mathbb Z .                 \tag{3}
\]
Then \(K\gg\log^* N\), uniformly over \(u,p\).
This measures the complexity of the observed seam itself, even
if changes of basis could compress the list of actual turns.

In particular take \(D=dR+r,\ \ell_D=bR+c\) with low
remainders \(r,c\). A turn in (2) contributes nothing on these
dates unless \(r\mathbin{\&}c=0\). Otherwise its test at
\(j=qR\) is \([q\le d][(d-q)\mathbin{\&} b=0]\).
Cancel pairs with the same \((d,b)\). At each \(d\) at most
two \(b\)'s are possible, since \(x_D\) changes by at most one
per step. Hence \(\gg\log^*N\) different time blocks retain
a turn after this cancellation. One endpoint mark cannot
account for this. Taking alternate blocks gives separated
internal ties. In the full word the two types of turn alternate,
so each side of the actual winner must have many tie dodges,
without requiring the surviving subset itself to alternate.

### Proof of the lower bound in (3)

Use the Newton extension \(F\) of degree at most \(s+1\)
of the labels through rank \(N+1\), as in
[the valuation proof](gilbreath-seam-valuations.md).
Subtract the \(K\) atoms \(P_{D_k}(v_k-i)\) and the top atom
\(P_{s+1}(N-i)\). The remainder has degree at most \(s\)
and in its expansion at \(p\), every order \(D>u\)
divisible by \(R\) vanishes by (3). Every remaining order
above \(u\) has the form
\[
            P_D(i-p)=P_D(p+D-1-i),\qquad R\nmid D.                \tag{4}
\]
The equality is negative binomial reflection modulo two.

The [actual four core](gilbreath-prime-entrance-tests.md#the-short-period-in-the-overlap) makes \(F\) constant on the labels
\([a,a+u]\), where \(a=x_{u-1}\).
Expand at its right end using \(x=a+u-i\). All nonconstant
orders through \(u\) vanish. Consequently on all ranks \(F\)
equals a constant plus the sum of the following truncated terms,
one for each of the \(K+1\) atoms and each surviving term (4):
\[
       \sum_{j>u}P_j(x)P_{D-j}(y),\qquad y=v-a-u,               \tag{5}
\]
where \(v\) is the corresponding reflected origin. This follows
by expanding \(P_D(x+y)\) and retaining just orders above
\(u\). The unknown lower-order part has disappeared.

Maintain a progression \(i\equiv z\pmod Q\), starting with
dyadic \(Q\ge\max(R,K+2)\) and \(z=p\). We will refine it by
powers of two. Say an atom is eliminated when
\[
                  P_{D\bmod Q}((v-z)\bmod Q)=0.
\]
This persists under refinement. All terms (4) are eliminated
already, since the low residue of \(v-z\) modulo \(R\) equals
\((D-1)\bmod R\), which misses a set bit of \(D\).

Write \(G(z)\) for the dyadic rounding up of
\(\exp\exp(Cz)\), with a sufficiently large fixed \(C\).
Use \(T=G(Q)\), \(B=G(T)\) and suppose \(N>3B\).
We claim some uneliminated atom has a set bit of value in
\([Q,B)\). If so, choose such a bit of value \(b\) and refine
to modulus \(2b\), choosing the bit of \(z\) at \(b\) to
make the corresponding bit of \(v-z\) zero. This eliminates
at least one more atom.

To prove the claim, suppose no such bit exists. As in the
valuation proof, if \(u\bmod B\ge T\), take \(L\) twice its
highest bit value, so \(u\bmod L\ge L/2\). Otherwise take
\(L=B\). Write \(x=x_1L+x_0\), \(0\le x_0<L\).
For each full block \(j=hL+r\) in (5) the sum is
\[
                 P_h(x_1)P_{D-hL}(x_0+y),                        \tag{6}
\]
by Lucas and Vandermonde. Start in \([L,3L]\) with a block of
constant \(x_1\) and use its half with \(x_0<L/2\).
For eliminated atoms every full block vanishes on the progression.
For the others the low factor in (6) is constant because all
bits of \(D\) below \(L\) have value less than \(Q\). Each
of the at most \(K+1\) remaining atoms introduces at most one
change of the quotient \(\lfloor(x_0+y)/L\rfloor\).
Take a consecutive subinterval of at least \(L/(2(K+2))\)
ranks without a change.

The first partial block contributes zero in the first case,
since only low indices \(r>u\bmod L\) are retained. In the
second case it is a full block minus terms with \(r<T\).
Each removed term is constant after refining to
\(i\equiv z\pmod T\) on this interval, even for the eliminated
atoms. Thus \(F\) is constant on one residue of step \(Q\)
in the first case or \(T\) in the second.

This contradicts the [opposite prime packets](gilbreath-seam-valuations.md#a-lower-bound-with-iterated-logarithms).
Indeed \(K+2\le Q\), and the interval is long enough that
each half has prime-value span \(\gg L/Q\), by minimum spacing,
exceeding \((L\log L)^{3/4}\). Prime values are of order
\(L\log L\). In the first case \(L\ge G(Q)\), and in the
second \(L=G(T)\). The cited construction gives both constant
runs of the required length, each meeting our progression.

After at most \(K+1\) refinements no atom remains to eliminate.
Consequently \(N\le3G^{\circ(2K+4)}(Q_0)\), where \(Q_0\)
is the least dyadic integer at least \(\max(R,K+2,C_0)\)
for a sufficiently large absolute threshold \(C_0\).
Each iteration increases the iterated logarithm by a bounded
amount. This proves the lower bound.

## A merger on a clean wall and finite checks

**FINITE-EXACT.** The positive half-gaps
\[
       (1,1,2,4,6,8,7,11,7,6,2,3,4,5,9)
\]
starting from three give \(N=14,u=2,s=9,p=5\), with the
required winning heights. The two starts \((2,5),(5,5)\) both
pay one into positive even marker children. Their paths join
at \((5,6)\) and meet the winner together at \((5,7)\).
The merger uses the split \((0,3,0)\) at columns 5 through 7
in row four. The meeting dodges a tie. Neither seam payment is
a payment on the three. All labels after three avoid two and
three, but the list skips the prime 13 and includes 119.

Run `python3 -B 04-computation/experiments/gilbreath_seam_to_winner.py`.
The [checker](../04-computation/experiments/gilbreath_seam_to_winner.py)
also enumerates all 349,520 strips of lengths two through nine
over \(\{0,3,6,9\}\), normalizing by three, retaining the 8,274
with a free winner of height three to the apex. It supplies a
marker by backward addition from one, which fixes exactly the
required parities. Across 9,682 starts it counts 9,194 immediate
ties, 286 paid comparisons and 202 splits in (1). It checks 63,306
seam readings in (2), 319,416 projected labels at dyadic widths
through eight, and separately 42,959 full blocks in (6) with
\(-9\le x,y\le9\), orders one through fourteen and widths two,
four and eight.
