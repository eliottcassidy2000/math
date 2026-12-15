# Collatz parity coding for the 6 → 4 → 3 → 2 branch

**PROVED, deterministic decoder.** Write each odd prime above 3 as
\(p_i=6k_i-1+2z_i\) with \(z_i\in\{0,1\}\). Retain the ordered list of
bins \(k_i\), with repetitions. For the part of a putative first failure
that feeds the last height 3, **two integers suffice to recover all the
discarded signs**. They are the depth \(u\) where the path first reached
3 and the position \(j\) of its height-4 parent. Even the position of the
original 6 need not be supplied. This uses both the 4 and the 3 in the
profile. No primality test is needed for the reconstruction.

The [sparse finite exclusion](gilbreath-six-sparse-grids.md) works on actual
primes through a specified bound. Here we study what the same path would
force at any scale. We use the [modulo-three strip](heraclitus_gilbreath_six_to_two_early_height_three_nested_marker_20261214.md),
the [marked parity decoder](gilbreath_height_six_terminal_three_colour_route_decoder_20261214.md)
and the [two-sided exposure argument](gilbreath-inside-out-exposure.md).
The endpoint alternatives here move a prime, so two incident gaps can
change. The order of exposure is what makes one change visible first.

## What is forced

For the odd-prime half-gaps \(g\) beginning at 3 use \(D x_i=|x_{i+1}-x_i|\).
If the first nonbinary left entry is 2 at depth \(N\), let \(s<N\) be
the last earlier left 1. The last cell of row \(s\) is 3 and uses
the last \(s+1\) gaps. Relabel just these \(s+2\) prime vertices from
0. They start above 3 because \(N-s\ge1\). Assume the larger-parent
route to the 3 goes directly from 6 to 4 in row one, stays at 4 until
row \(u-1\), then stays at 3 from row \(u\) through \(s\).
Here \(2\le u\le s\).

There is a start \(0\le j\le s+1-u\) such that

1. The \(u\) gaps starting at \(j\) are all \(2\bmod4\) and include
   the initial pair 6 and 2 in some order.
2. Every entry of \(y=D^{u-1}g\) in this terminal cone is \(1\bmod3\).

For (1), the zero siblings after the first step force every first
difference in the support of the marked 4 to be divisible by 4.
For (2), all entries of row \(u\) in the cone are multiples of 3 by
the same [constant-height argument](gilbreath_prime_gcd_fences_and_late_tolls_20261214.md).
Thus \(y\) is constant modulo 3 and contains the pair 4 and 1.
These are necessary tests. The integer path still needs to be checked.

## A seed with no unknown bit

Put \(d_i=k_{i+1}-k_i\). Since \(g_i=3d_i+z_{i+1}-z_i\), the core
forces
\[
           z_{i+1}-z_i\equiv 2-3d_i\pmod4\qquad(j\le i<j+u).
\]
The left side belongs to \(\{-1,0,1\}\), so every change is specified
uniquely or the test fails. At least one is nonzero since the gap 2
is not divisible by 3. This pins both ends of that change and hence
all \(u+1\) signs in the core. For comparison a core consisting only
of gaps 6 permits both constant orientations.

## One new sign or rejection

Slide one step to the right with the last \(u\) signs known. For the
new sign \(v=0,1\), let \(F(v)\) be the apex of the latest \(u\)
half-gaps. Only the last gap changes, by one. The path of its influence
is a sequence of integer folds \(x\mapsto|x-c|\) with fixed centers.
Each takes neighboring integers to neighboring integers. Thus
\(\delta=F(1)-F(0)\) equals \(+1\) or \(-1\), and the only candidate is
\[
           v=\big[(1-F(0))\delta\big]_3 .
\]
Use the least nonnegative residue. Reject 2 or any choice not giving
a strictly increasing list of vertices. Even when two vertices have
the same bin, the algebraic calculation may provisionally use zero or
negative gaps for the invalid choice. It is rejected by the strict
ordering test. Reversal gives the same rule at the left end, with
the new sign changing the first gap by minus one. For fixed bin steps
the update of the length-\(u\) sign window is therefore a **partial
bijection**. Every extension uses an actual entry of \(y\).
Extending on both sides recovers the entire terminal word.

Consequently at most \(s+2-u\) sign strings can carry this profile
at a given \(u\), and at most \((s-1)(s+2)/2\) if \(u\) is unknown,
by summing over \(2\le u\le s\). Also, two distinct sign strings
passing just the strip test for the same \(u\) cannot agree on any
\(u\) consecutive signs. Their Hamming distance is at least
\(\lfloor(s+2)/u\rfloor\). This last conclusion does not require a core.
For instance, any run of \(u\) signs pinned by external congruences
allows reconstruction and a direct contradiction test in either direction.

## The Collatz analogy, made exact

For shortcut Collatz take \(T(n)=n/2\) for even \(n\) and
\(T(n)=(3n+1)/2\) otherwise. As in the
[Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13),
encode the current \(u\) orientation bits as the first \(u\) parities
of a Collatz seed \(n\bmod 2^u\). The finite fact follows by induction.
Adding \(2^u\) leaves the first \(u\) parities unchanged and increases
\(T^u(n)\) by \(3^w\), where \(w\) counts their ones. Each step halves
the difference and each odd step also triples it. Since \(3^w\) is odd,
the two lifts give opposite next parities. From the empty itinerary
this proves uniqueness at every length.

Thus an accepted edge selects exactly one of the two Collatz lifts.
Taking the representative \(0\le n<2^u\), the next window has code
\[
     T\!\left(n+2^u[(v-T^u(n))\bmod 2]\right)\bmod 2^u.
\]
This is a restricted shift of finite parity words. Collatz alone allows
both lifts. The mod-three rejection comes from the integer Gilbreath
folds and the prescribed bins, independently of the multiplier in \(T\).
Nothing about eventual Collatz descent is assumed or deduced.

Rule 90 also reads the marked position back. With forward shift \(S\)
and \(\Delta=1+S\) over \(\mathbb F_2\), the parity of row \(r\) is
\(\Delta^{r+1}(k+z)\). This follows by taking the first difference
in the prime coordinates above. Trace the final odd 3 back to row \(u\)
by choosing the odd parent each time, since the sibling is zero.
At the transition choose the even parent of the pair \(4,1\), recovering
\(j\). On its support write \(g_i=2+4v_i\). Now apply \(\Delta\) to
the bits of \(v\). The marked 4 divided by 4 is odd, so the unique
odd parents find the original 6, including at the pair \(6,2\).
The [earlier parity conjugacy](collatz_27_127_rule90_conjugacy_and_single_board_odd_clock_obstructions_20261214.md)
explains the shift and Pascal coordinates. The integer tests above
supply the information lost by parity.

## A real interior example

The consecutive primes
\[
   9857,\ 9859,\ 9871,\ 9883,\ 9887,\ 9901,\ 9907,\ 9923
\]
give the following integer triangle.
~~~text
1 6 6 2 7 3 8
 5 0 4 5 4 5
  5 4 1 1 1
   1 3 0 0
    2 3 0
     1 3
      2
~~~
The larger-parent path has heights \(6,4,4,3,3,3,2\). The terminal
3 uses the primes beginning at 9859. Its core \(6,6,2\) fixes \(1110\)
in the convention \(6k-1+2z\). The next bin offers 9899 or 9901.
The last three gaps would be \((6,2,6)\) or \((6,2,7)\), giving
\(F(0)=0\) and \(F(1)=1\). The strip demands the second choice.

The last three known signs are \(110\). The corresponding Collatz
seed is \(3\bmod8\). The orbit \(3,5,8,4\) would give next bit 0.
The accepted lift is \(11\bmod16\), with orbit \(11,17,26,13\) and
next bit 1. The example is internal to the prime sequence, and even
its own left edge already has 5 on row one. A local ban on this
profile is impossible.

**OPEN.** This bounds the number of compatible orientations for fixed
bins. Even one surviving string can be the true prime string. A uniform
rejection for actual bins or a proof that their actual signs always
disagree somewhere is still missing.

## Replay

    python3 -B 04-computation/experiments/gilbreath_six_collatz.py
    python3 -BO 04-computation/experiments/gilbreath_six_collatz.py

**FINITE-EXACT.** For \(u=2,\ldots,5\), all \(u\) bin steps in
\(\{1,2,3\}\) and all \(2^u\) initial signs, 7,658 of 9,324 updates
pass. Each agrees with direct enumeration, the inverse and the Collatz
lift. A separate sieve uses every consecutive-prime cone from 5 through
one million whose apex is 3 with direct ancestry \(6,4,\ldots,3\).
All 1,203 recover their original labels and marked position, including
155 cores with extensions on both sides and 325 cones containing twin
primes. These interior examples test the mechanism before imposing the
final wall condition.
