# The dates when the three has a choice or faces an expensive rival

**PROVED, using the prime inputs in [the alternating-tail theorem](GILBREATH-ALTERNATING-TAIL.md).** No bound on the height of the surrounding cut is needed. We locate actual choices on the unpaid three **or** many recent payments by a specified neighbor. The latter is a different winner. Neither event can be charged as a loss of height on the marked three.

## Two consecutive dodges on primes

**FINITE-EXACT.** In the [local example](GILBREATH-ANCHORED-SIX.md) on the consecutive primes from 12,275,021,747 to 12,275,021,833 the half-gaps are
$$
 (1,2,4,3,2,6,7,8,4,5,1).
$$
Number gaps from zero. Follow the larger parents backwards from the final two and read the expansions forward, writing $L$ for a new left gap. The source is gap 5, the word is $LRRLRLRRLL$, and the earlier local wall is $1110110110$. Start on row two, column four. After one $R$, the [straight-wing test](GILBREATH-STRAIGHT-WING.md) for two $L$ moves wants $(1,1)$ to the left on row two in units of three. It gets $(1,0)$. The first $L$ works, the second would tie, so the winner goes right. Now start on row three, column four. With sides exchanged the same calculation gives $LRL$. At each threatened date, the two possible comparisons really are $(3,3)$ and $(3,0)$. The dates share some input cells, but the two ties occur in different rows. This is a local wall far from prime 3.

In general a reversal after **one free step**, when both steps are free, requires a rejected tie at the first step. Indeed the neighbor on the rejected side updates as $y\mapsto |y-3|$ and must become zero. Conversely if both neighbors are zero (a split), the next move, if free, must be **straight**. The other child is also three, hence reversing would tie. A split therefore forces one common constraint on both competing continuations.

## Locations without a cap

Use the consecutive odd prime triangle starting at 3. Suppose the first nonbinary wall value is two at $n$, with selected top half-gap six. Write $s$ for the last earlier wall one, $X=A(s,n-s)=3$ and $k$ for arrival at three. Use only the support of $X$. By [the four dates argument](GILBREATH-PHASE-BOXES.md#back-to-the-same-winning-three), $k\le n^{17/30+o(1)}$, $s=n^{1-o(1)}$ and every step $k+1,\ldots,s$ on the winner is free. Everything on row $k$ of this support and below is divisible by three by [route gcd](GILBREATH-ROUTE-GCD.md).

Fix
$$
  17/30<\alpha<\beta<1,\qquad 0<\lambda<\alpha,\qquad
  D=2^{\lceil\alpha\log_2 n\rceil},\quad
  m=\lfloor\lambda\log_2 n\rfloor,\quad F=12(m+2)2^{m+1}=o(D).
$$
Let $v_t$ be the rightmost gap on the path at time $t$. Mark $(t,v_t)$ for $D/2\le t<s$ only when both neighbors are available in the support of $X$ and at least one of these tests passes.

1. Both neighbors are zero.
2. Steps $t+1,t+2$ exist through $s$ and expand the same way. At time $t$ the neighbor on the **opposite** side is at least six. Follow its own larger parents back $F+2$ steps. It made at least $m$ positive payments during those steps.

The second test requires a single rival of height at least $3(m+2)$ on row $t-F-2$ since every payment is at least three. Its top gap is at least as large. It cannot be the selected six for large $n$.

**Theorem.** The minimum total [phase box cost](GILBREATH-PHASE-BOXES.md#the-cover-and-its-weight) of covering these marks tends to infinity along any such late failures. Each box can use its own dyadic modulus $B\ge n^\beta$ and covers $D$ consecutive residues in each coordinate. Its cost for date origin $0\le r<B$ is $1+w(q\mathbin{\&}(q-1))$, where $q=\lfloor(r+D-1)/(2D)\rfloor$ and $w$ counts runs of ones. Under attainment of the rightmost mod-four spectral edge, the minimum **number** of boxes tends to infinity.

In particular there is unconditionally at least one mark. Under attainment one can select an unbounded number with disjoint payment intervals. Indeed for any common allowed modulus take a maximal collection of marks separated by at least $D$ in the maximum of the two circular distances. Four boxes per selected point cover the set. Ordinary time separation is at least $D$ since $v$ moves at speed at most one. This counts actual payments at distinct dates even when rival ancestries merge. Unconditional cost growth alone does not give that count.

### Proof

The [imbalance record proof](GILBREATH-IMBALANCE-RECORDS.md#imbalance-records) uses a cap $M\ge2$ in just one way. At each equal pair in a nonsplitting string the opposite rival is at least two in normalized units and has at most $M-2$ deadline updates in **any** preceding portion of the string. Each update uses a distinct positive payment. Thus in any $F+2$ successive interior moves with no marked pre-move state, all after the cutoff, the proof applies verbatim with $M=m+1$. Every considered rival has fewer than $m$ payments since the start of the string, by test 2. After discarding $F$ moves the final pair must alternate.

Choose $\alpha<\alpha'<\beta$ and the corresponding dyadic cutoff $D'$ at $n^{\alpha'}$. The states with two sides available end at a single boundary. Let $e$ be the first state with a side exhausted. All remaining directions are constant. For $t\ge D'-2$ an equal pair at steps $t+1,t+2$ with $t+1<e$ has a mark in $[t-F,t+1]$, by applying the preceding paragraph to steps $t-F+1$ through $t+2$. Their earliest state exceeds $D/2$ for large $n$.

Apply the [run endpoint theorem](GILBREATH-ALTERNATING-TAIL.md#price-only-the-ends-of-runs) at cutoff $D'$. On $[D',s)$ all active dates are turns. A first or last turn of a run adjoins a nonturn, except at the clipping dates. A nonturn at $j$ means an equal pair at steps $j,j+1$. Thus all run endpoints are within $F+3$ in both coordinates of a mark, except for the cutoff $D'$ and dates within two of $e$ (including the possible last turn at $s-1$ when $e=s$). Bill the cutoff at bounded cost and erase one box around $e$.

Enlarge each original box to side $D'$ by reducing both origins by $D/2$ modulo its $B$. This covers the required neighborhoods. The new date quotient differs from $\lfloor qD/D'\rfloor$ by at most one without wrap. Right shift cannot increase the number of one-runs, changing by one alters it by at most one, and clearing the lowest bit changes it by at most one. At wrap the new quotient is $B/(2D')$. Hence bounded total cost would stay bounded after erasure, contrary to the endpoint theorem. The same argument works with bounded box count under attainment.

**OPEN.** Even if all large rivals are ruled out, the first test creates two free children and a tie between them. We need an obstruction on the particular child that goes on to $X$. The [orientation test](GILBREATH-UNIQUE-DODGE.md) below addresses consistency across the entire support.

**Reproduce** with `python3 -B gilbreath_dodge_locations.py` in this directory. The [checker](gilbreath_dodge_locations.py) tests every odd label of the displayed interval by trial division, follows the actual winner and checks both wings. It also checks 180,224 enlargements with modulus 4096, $D=2^a$ for $1\le a\le8$, $D'=2^c$ for $a<c\le10$, and all date origins.
