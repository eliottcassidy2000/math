# The direct six-to-four branch can have two long plateaus

**PROVED for synthetic positive integer tapes.** There exist first
failures at arbitrarily large depths \(N\) with a larger-parent route
\[
                      6\longrightarrow4\longrightarrow3\longrightarrow2
\]
making positive payments only into rows \(1,u,N\), with \(u\) growing
on any prescribed scale \(N^\alpha\), \(0<\alpha<1\), up to constant
factors. The tapes can have cap six and begin with the first eight
actual half-gaps of the odd primes. In the support of the preterminal
3, row \(u-1\) has one 4 and all other values 1.

This gives a precise obstruction to a proposed exclusion based on the
[residue strip](gilbreath_height_six_terminal_three_colour_route_decoder_20261214.md),
the [timing inequalities](gilbreath_height_six_to_two_nested_plateau_timing_20261214.md)
and the [growing lower bound on entry depth](gilbreath-growing-depth-local-gcd.md).
They permit these two plateaus even when the entire residue strip is
realized with its smallest possible positive heights of the specified
parities. **OPEN for the actual prime sequence.** The examples violate
a prime wheel outside their matched prefix.

## Exact inverse for a binary part of the first row

Use adjacent absolute differences \(D\). Work in reversed spatial
order, writing \(w=(2,6,\ldots,1)\) for the reverse of the actual
input of length \(N+1\). Thus the wall to be tested is the **right**
edge of this triangle. Assume all entries of \(Dw\) after its initial
4 are binary. Write \(Dw=(4,b_0,\ldots,b_{M-1})\), \(M=N-1\).
Fix \(2\le u\le N-2\) and set \(d=u-2\).

There is exactly one binary word \(b\) giving row
\[
           D^{u-1} w=(4,1^{N-u},0),
\]
where the superscript on a letter denotes repetitions. It is
\[
              b_i=\binom{i}{d}\bmod2\ \oplus\ [i=M-1].
              \tag{1}
\]
The uniqueness concerns the binary difference word, before imposing
the endpoint height 1. Positive tapes of cap six realizing it with
that endpoint exist **if and only if**
\[
         \sum_{i=0}^{M-1}b_i\ge5,\qquad
         \binom{M}{d+1}\equiv0\pmod2.                         \tag{2}
\]

Indeed all cells after the first column remain binary. Once the first
column drops below 4 it cannot recover, so it must skip only zeros
during the \(d\) steps from row one to row \(u-1\). The first \(d\)
left-edge reads of \(b\) must vanish, which is equivalent by triangularity
to its first \(d\) letters vanishing. Now adjacent XOR on the binary
part must produce all ones except a final zero after \(d\) steps.
The newest coefficient of each such read is one, so the remaining
letters are determined successively. Pascal addition sends
\(\binom{i}{d}\bmod2\) to all ones after \(d\) XOR steps, and the last
toggle changes only the last output. This proves (1), including \(d=0\).

Each one of \(b\) allows a step of size one from the current height
and each zero forces it unchanged. Reaching 1 from 6 requires an odd
number of unit steps at least five. The parity follows from the
hockey-stick identity and the final toggle. Conversely take the
five steps down, then shuttle between 1 and 2 for the remaining even
number of steps. This proves (2).

Row \(u\) is now \((3,0^{N-u-1},1)\). The two endpoints persist until
row \(N-1\), which is \((3,1)\), giving final apex 2. This is the
first failure, since the rightmost input is 1 and the entire first
difference row except its far-left letter is binary. The 6 at
index 1 in reversed order pays 2 against its neighbor, stays at 4
up to row \(u-1\), pays 1 to enter row \(u\), then pays nothing
until its last unit. Its height-three cone excludes the toggled last
site of row \(u-1\). On that cone the entire row is \(1\bmod 3\).

## Matching the first eight genuine prime gaps

Choose \(d\) a positive multiple of 8. Let \(Q\) be the smallest
power of two strictly above \(d\). Take \(M=hQ\) for any even
\(h\ge10\). The untoggled word in (1) is \(Q\)-periodic by the
binary submask rule, and at least the last eight entries in each
period are ones, since the low three bits of \(d\) vanish. Its weight
over \(h\) periods is even. After toggling, \(b\) has odd weight
at least \(8h-1\), and ends with at least seven ones followed by zero.

In the usual orientation begin with
\[
                       1,1,2,1,2,1,2,3 .
\]
These are the half-gaps from 3 through 29. They use the zero and six
ones at the end of \(b\) read backward. There remains an odd number
of unit steps at least three, starting at 3. Shuttle between 3 and 4,
reserving the last three steps to reach 6. At every zero stay in place.
Append 2 as the final entry. The resulting tape has precisely the
required form. No tape in this binary-first-difference class can match
the next actual half-gap 1 from 29 to 31 at these lengths, since the
change from 3 to 1 is 2.

For example let \(d=2^k\) tend to infinity and choose even
\(h\asymp d^{1/\alpha-1}\) with \(h\ge10\). Then \(Q=2d\),
\(N=1+hQ\) and \(u\asymp N^\alpha\). In particular one may choose
\(\alpha=1/3\). All these tapes have \(d+1\) consecutive copies of
6 next to the final 2 since the first \(d\) bits of \(b\) vanish.
Five consecutive prime positions in such a run would advance by 12
modulo 5 and hit every residue, impossible at those large positions.
The actual surviving route may have nonbinary values in the earlier
difference rows. That missing information is essential to using the
prime wheel, even with the same terminal strip and payment times.

## Finite replay

Run `python3 04-computation/experiments/gilbreath_six_pascal_entrance.py`
and repeat with `python3 -O`. Across all binary words of lengths 3
through 13 and every allowed depth, the direct integer recurrence gives
exactly 66 successful pairs in 163,848 tests, one word per length and
depth. An independent walk on heights 1 through 6 accepts 1,000 and
rejects 953 prescribed words through length 64. All successful lifts
give the claimed three payments. The sixteen combinations
\(d=8,16,\ldots,64\) and \(h=10,12\) also match the eight prime
half-gaps and the long run of sixes.
