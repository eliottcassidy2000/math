# Zeckendorf one-apex tournaments at quadratic logarithmic width

**PROVED.** Write \(N=2^t m\), \(m\) odd. At every common chain
width above an explicit threshold
\[
        O\big((1+\log N)(1+\log m)\big),
\]
every class modulo \(N\) containing an odd integer is attained by
the **ordinary Hamiltonian-path count** of a strong tournament.
The chain has just one additional vertex, the apex. Its word
begins in 1, ends in 0 and never has adjacent ones. Thus this
uses only the alphabet of moves \(0,10\). At dyadic moduli the
width is linear in the number of bits.

The [earlier buffer construction](chan-pak-one-apex-all-modulus-buffered-bit-compiler.md)
encoded individual bits with long guards. The
[short-loop bank](kaczynski-chan-pak-fixed-partner-all-moduli-common-width-short-loop-bank.md)
reaches all moduli at \(O(N\log N)\) common width for a richer
pair of marked coordinates. The [two-loop bound](hadamard-chan-pak-two-positive-dyadic-linear-width-loops.md)
achieves linear dyadic width in the unrestricted binary grammar.
Here simultaneous control uses three coded versions of a single
bit, canceling its pair interactions in the actual count. The
odd modulus costs \(O(\log m)\) repetitions by a two-coordinate
pigeonhole argument. This bounds the **length** of the output.
Finding the repetitions by the explicit search can require
\(O(m^2\log m)\) table operations.

The [Zeckendorf conflict obstruction](../05-knowledge/results/session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md)
rules out treating a long path as the full conflict graph of odd
cycles. Here the no-adjacent-ones condition belongs to the apex
comparisons. The [same admissible language](gauss-affine-3-to-5-single-seed-zeckendorf-control.md)
of length \(n\) has \(F_{n+2}\) words, by splitting at \(0\)
and \(10\). With place values \(F_2=1,F_3=2,\ldots\) from the
right they encode the integers from 0 through \(F_{n+2}-1\)
exactly once, by that split and the Fibonacci recurrence. The
actual counts use powers of two. In particular 1000 and 1010
both give nine paths. The construction steers a residue while
retaining a legal Zeckendorf address.

## The quadratic term

Identify a word of length \(n\) with the positions \(P\) of its
ones, starting at zero. Orient the chain forward and let the apex
beat just \(P\). Strongness follows from the cycle traversing
the entire chain from the apex and back. Each odd cycle uses
the apex, a first position \(i\in P\), a last \(j\notin P\)
with \(j>i\), and an even subset strictly between. The
[odd-cycle formula](tournament-lyndon-even-graph-primitives.md)
therefore gives
\[
 H(P)=1+\sum_{i\in P}2^{n-i-1}
            -\sum_{i<j,\ i,j\in P}2^{j-i-1}.                 \tag{1}
\]
Indeed if all later positions were zero their contributions
would sum to \(2^{n-i-1}\), including the weight two at distance
one. Excluding later ones only requires corrections at distances
at least two by admissibility. Forgetting that restriction would
already give the wrong answer on 110.

Use \(k\) sites in one row, at \(s_i=3(k-1-i)\) for \(0\le i<k\).
Given a bit \(x_i\), fill the two consecutive places starting
at \(s_i\) according to the table.

| Row type | Bit zero | Bit one | Change \(A\) in forward moment | Change \(B\) in backward moment |
|---|---|---|---:|---:|
| a | 00 | 10 | 1 | 1 |
| b | 10 | 01 | 1 | \(-1/2\) |
| c | 01 | 10 | \(-1\) | \(1/2\) |

The moments are sums of \(2^j\) and \(2^{-j}\) over occupied
places relative to the local origin. The unused third place
keeps ones separated. The key identity is
\[
                   \sum_{\text{types}} AB=1-1/2-1/2=0 .
\]
For two sites at origins \(s<s'\), the mixed coefficient of
their two bits in the pair sum of (1) is \(2^{s'-s-1} BA\).
It vanishes on adding the three rows. Complementing the input
bits of any entire row negates both moment changes and leaves
that product unchanged. Now take each of the three rows twice,
once with input \(x\) and once with input \(\bar x\). The
sum of the six **internal** pair costs is constant. It is
affine in the bits after cancellation, and unchanged under
simultaneous complementation. This last argument is over the
rationals, before reduction.

## Writing the low bits

All rows of this section have length \(L=3k+t+6\), with
unused places zero. Every occupied place is far enough from
the next row and the end that different rows do not interact
modulo \(2^t\), and their first sum in (1) vanishes modulo
\(2^t\). Use three groups of six rows, one for each
\(q=0,1,2\). In group \(q\), let \(x_i\) be bit \(3i+q\)
of an integer \(a\), from the low end. In the uncomplemented
type a row add a single fixed one at
\[
                       p=3(k-1)+2+q.
\]
Its interaction with the variable part, relative to zero
input, is \(-\sum_i2^{p-s_i-1}x_i\).
Thus the three groups together change \(H\) by exactly
\(-2a\bmod 2^t\). Take \(k=\lceil(t-1)/3\rceil\) for \(t\ge2\).
For \(t\le1\) omit this section. The rows are actual choices
of arcs conditional on the common input bits.

## Odd-modulus rows with both boundary moments fixed

Assume \(m>1\). Take \(k=\lceil\operatorname{bitlength}(m)/3\rceil\)
and now \(L=3k+2t+6\). Choose a sequence
\(\epsilon_j\in\{-1,0,1\}\), starting with \(+1\), of length at
most \(r=\operatorname{bitlength}(m^2)\) such that
\[
             \sum_j\epsilon_j 2^{Lj}=
             \sum_j\epsilon_j 2^{-Lj}=0\pmod m.                \tag{2}
\]
Indeed the \(2^r>m^2\) subsets of indices give a repeated pair
of sums. Subtract, drop leading zeros and negate if needed.
All powers of two are units here.

Call the following stack a collection of successive rows of one
type. At row \(j\) write \(x,\bar x\) or a blank row according
as \(\epsilon_j=1,-1,0\). Use six stacks, one per type and
complement convention, meaning that for the second stack of each
type the two nonblank choices are interchanged. By (2) both
moments of **each stack individually** are independent of the
input modulo \(m\). Consequently the first sum in (1) and the
interactions with exterior positions, including any other stack,
are independent of this input modulo \(m\).

The **internal** pair costs summed over the six stacks are
constant even before reduction. Within a single row index this
was just proved. For two nonblank row indices \(j<j'\), terms
from sites \(i,i'\) have a mixed coefficient proportional to
\[
      2^{L(j'-j)+s_{i'}-s_i-1}
                   \epsilon_j\epsilon_{j'} B A .
\]
The sum over types vanishes, including when \(i=i'\) after
reducing \(x_i^2=x_i\). The remaining affine expression is
again invariant under complementation by the paired stacks.
This proves cancellation for the entire unmarked collection.

## Reading the odd address

For each \(q=0,1,2\) let \(x_i\) be bit \(3i+q\) of a new
integer \(b\). Use three copies of the six stacks for that
input. Put
\[
           p=3(k-1)+2+q+t,\qquad S_\pm=\sum_i 2^{\pm s_i}x_i.
\]
In the first copy, add a marker at \(p\) of the first row
of the uncomplemented type a stack. In each of the other
two copies add it at \(p+1\) of the first row of the
complemented type a stack. No marker touches another one.
Its interaction outside its stack is fixed modulo \(m\).

For the first marker the variable moments to its left are
\(S_+,S_-\), measured from the stack origin. To its right
they are their negatives by (2). Its variable contribution
to (1) is therefore
\[
               -\tfrac12(2^p S_- - 2^{-p}S_+)\pmod m.
\]
For each of the next two markers replace \(p\) by \(p+1\)
and reverse the sign. The \(S_+\) term cancels. The result
is \((3/2)2^p S_-\). Summed over \(q\), this is exactly
\(6\cdot 2^t b\bmod m\). The added distance \(t\) also
prevents every marker from changing the low bits through
a variable interaction. In that dyadic calculation, different
rows are separated and the six internal costs cancel at
each fixed row index. No modular inverses of two are used
for the dyadic part.

## The last factor three and assembly

At the beginning reserve \(5D\) positions, \(D=2t+3\), placing
a one at zero. Allow \(h=0,1,2\) additional pairs of ones at
\((D,2D)\) and then \((3D,4D)\). Each pair has zero forward
and backward moments modulo three since \(D\) is odd. Its
internal correction to (1) is \(-2^{D-1}=-1\bmod3\).
It changes nothing modulo \(2^t\), since all header distances
are at least \(D\). Any extra zero padding may go immediately
after the header. Use any fixed order of the groups thereafter.

1. Compute \(H_0\) with \(a=b=h=0\). Set \(a\) to the least
   nonnegative solution of \(2a=H_0-z\bmod2^t\) for the desired
   class \(z\). At \(t=0,1\) take zero.
2. If \(3\mid m\), choose \(h\) to obtain \(z\bmod3\). Otherwise
   set \(h=0\). Recompute the count \(R\) at \(b=0\).
3. For \(m>1\) solve \(6\cdot2^t b=z-R\bmod m\). The gcd of
   the coefficient with \(m\) is precisely \(\gcd(3,m)\), already
   handled. A solution \(0\le b<m\) fits the given digits.

This proves the claim. The total sufficient width is
\(5D+18L_{\rm low}+54r L_{\rm odd}\), omitting absent sections.
If the sequence in (2) is shorter, pad the difference with zeros
in the header. The tournament order adds one to the chain width.
All of the displayed steps preserve a strong admissible cut.
The argument controls congruences even for the forbidden exact
counts 7 and 21. It gives no proof that every odd integer from
23 itself occurs. In particular even the smallest possible
strong width-\(n\) construction for this grammar has
\(H\ge 1+2^{n-2}\) for \(n\ge3\), just from the endpoint
inversion. Reducing that overhead for absolute targets is open.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_zeckendorf_construction.py)
uses all strong admissible cuts through chain width nine with an
independent endpoint subset recursion. It constructs every odd-
representable class through modulus 32 at two widths and tests
six larger moduli. It evaluates actual words by the
[one-apex recurrence](chan-pak-intersecting-triangle-cores.md)
with the prefix held modulo twice the requested modulus.

    python3 -B 04-computation/experiments/chan_pak_zeckendorf_construction.py
    python3 -OB 04-computation/experiments/chan_pak_zeckendorf_construction.py
