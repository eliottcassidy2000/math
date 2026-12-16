# Integer first failures with the record, both long plateaux and any fixed wheel

**PROVED for translated offsets.** For every finite set of wheel
primes there are arbitrarily long positive integer half-gap words
beginning with 1 whose first nonbinary wall value is 2. The genuine
larger-parent route is \(6\to4\to3\to2\), and the
[orientation strip](gilbreath-six-collatz.md) and the
[record test](gilbreath-orientation-record.md) both hold. The entrance
can have order \(\log N\), and the last zero run can tend to infinity.
Even the total physical span can be \((1+o(1))N\log N\).

For a wheel prime \(p\), we require that \(0,2g_0,2(g_0+g_1),\ldots\)
omit some residue modulo \(p\). By CRT the entire list of offsets can
be **translated** to avoid all the specified primes simultaneously.
This is not a list of actual consecutive primes starting at 3. Indeed
the first gaps here are \(1,2\), which would give \(3,5,9\) at that
fixed start. The [two-ramp construction](gilbreath-six-ramp.md) works
on all wheels at once but has the entrance comparable to total depth.
Here we have the first-failure and timing conditions, at the expense
of choosing the wheel before the word.

## A row of pulses

Let \(M\ge14\) be 14 modulo 16 and divisible by the specified odd
primes. Let \(P\ge M+2\) be a power of two, \(\ell\ge1\), and
\(1\le a\le P,\ a\equiv1\bmod4\). Put
\[
  N=(2\ell+2)P+a+1,\qquad s=N-a,\qquad u=P+2.
\]
Use \(x^{[j]}\) for \(j\) repetitions of a symbol. We will construct
\(g_0,\ldots,g_N\) with \(g_0=1\), ending in \(2,6,6\), such that
\[
 Dg=1^{[P+a]}\big(2^{[P]}3^{[P]}\big)^{[\ell]}4^{[P]}0.
\]
Here the bracketed exponent of a block repeats the whole block.
Then \(D^2g\) consists of ones at \(a-1+jP\) for
\(1\le j\le2\ell+1\), one final 4 at \(a-1+(2\ell+2)P\),
and zeros elsewhere. Thus any window of \(P\) entries up to but
excluding the 4 is binary. Its apex is the XOR of the window by
Lucas, since the depth is \(P-1\). The final such window including
the 4 has no other positive entry. It follows that
\[
 D^{u-1}g=0^{[a]}1\cdots1\,4,\qquad
 D^u g=0^{[a-1]}1\,0\cdots0\,3 .
\]
The whole row \(u-1\) on gaps \([a,N]\) is 1 modulo 3.
From row \(u\) to row \(s\) the rightmost 3 travels through zeros,
and the isolated 1 evolves by the binary rule up to its left.
Since \(s-u=(2\ell+1)P-1\) ends with \(\log_2 P\) one bits,
\(\binom{s-u}{i}\) is odd for every \(0\le i<a\).
Consequently \(D^s g=1^{[a]}3\), followed by \(0^{[a-1]}2\)
and hence a 2 at depth \(N\). The initial two wall entries are
1 and 1, and every earlier wall value from row 2 is binary since
the final large entry has not yet reached it. The traced 4 in
row one is the penultimate entry, from the final \(2,6\) pair.
It folds against the last zero, then stays 4 to row \(u-1\),
pays one at \(u\), stays 3 to \(s\), and pays one at \(s+1\).
This gives the stated direct route.

The only first differences divisible by 4 are the final \(P+1\)
entries. The last \(P+2\) gaps are all \(2\bmod4\). Therefore the
[executable cutoff](gilbreath-rule30-eight-orientations.md)
is exactly \(u\) and its last nonmultiple marker is \(a-1\).
The no-earlier-run condition follows from the record theorem, or
from \(w_{u+h}=\binom{h}{a-1}\bmod2\) through \(s\) and the
nonzero column at \(a-1\).

## Choosing signs to pass the wheel

List the signed increments \(g_{i+1}-g_i\) in order. A cycle
\(C(d)=(d,-d,-d,d)\) based at height \(M\) returns to \(M\).
Use these instructions.

* Start at 1, rise by unit steps to \(M\), use
  \((P+a-M-3)/4\) cycles \(C(1)\), then use \(1,1,-1,-1\).
* For each of the \(\ell\) pairs of blocks, use \(P/4\) cycles
  \(C(2)\) followed by \(P/4\) cycles \(C(-3)\). In the last pair
  replace the last two cycles \(C(-3)\) by
  \((-3,3,3,3,-3,-3,-3,3)\).
* Use \((P-(M+2)/4)/4\) cycles \(C(-4)\), descend by 4 from
  \(M\) to 2, then use \(4,0\).

All counts are nonnegative integers and all gaps lie in \([1,M+6]\).
The increments give exactly the required row one. Work modulo an
odd prime \(p\mid M\). In offset coordinates a step based at gap
\(x\) advances by \(2x\) **before** changing the gap. The initial
ascent therefore gives offsets \(j(j+1)\) and arrives at \(M\)
with offset zero. A cycle \(C(d)\) based at \(M\) and offset \(t\)
uses only \(t,t+2d\) and returns to \(t\). The four exceptional unit
steps use \(0,0,2,6,8\) including their endpoints. Both types of
middle cycle now start at 8. The eight exceptional steps visit
\(8,8,2,2,8,20,26,26,20\). The cycles with \(d=-4\) start at 20.
Summing the final descent, including the gap 2, gives
\(20-4j(j-1)=21-(2j-1)^2\) modulo \(p\), ending at 21.
The two final sixes add the offsets 33 and 45. Thus every offset
belongs to
\[
 \{j(j+1):j\in\mathbb F_p\}\ \cup\
 \{21-j^2:j\in\mathbb F_p\}\ \cup\ \{8,26,33,45\}.
\]
For \(p\ge23\) the quadratic centers \(-1/4,21\) are distinct
since \(85=5\cdot17\). The intersection has size at least
\((p-1)/4\) by the [quadratic image count](gilbreath-six-ramp.md#why-the-two-quadratic-images-cannot-cover-a-large-prime).
The union including the four extra points has at most
\(p+1-(p-1)/4+4<p\) classes. For \(p=3,5,7,11,13,17,19\)
the displayed set omits \(1,4,4,3,1,1,3\) respectively. For 2 all
offsets are even. This proves the wheel claim.

## Scales and the surviving obstruction

Let \(M\) tend to infinity through the allowed congruences, take
the least possible \(P\), and set \(\ell=\lfloor e^{2M}/(2P)\rfloor\).
Then \(\log N\sim2M\) and \(u\asymp\log N\). One may use \(a=P-3\).
The cycles have mean gap \(M\) and only \(O(P)\) gaps are outside
cycles, so the total physical span is \((1+o(1))N\log N\).
Even a growing wheel through \((1-o(1))\log\log N\) is possible.
Take the least allowed \(M\) divisible by all odd primes through
\(Y\to\infty\), so \(\log M\sim Y\) by the prime number theorem
and the multiplier needed modulo 16 is at most 16.

The construction has a specific obstruction on actual primes.
Except for the last 3, row \(u\) is **zero** on the terminal strip.
Even requiring just even entries there would make the gap bits
periodic on \([a,N-1]\) with the least dyadic period candidate
\(Q\ge u\), by propagation to row \(Q\) and the binary identity
\((1+S)^Q=1+S^Q\). For \(a\le N^{1-\epsilon}\) and a sublinear
power cutoff on \(u\), this contradicts
[prime mismatch in logarithmic bands](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md).
A real branch in this range needs odd multiples of 3 in the interior.
There is also no all-wheel claim. Repeated cycles have physical stride
\(8M\), so sufficiently many of them cover every class modulo any
fixed odd prime not dividing \(M\).

## A larger record that also passes the power-band gap mismatch test

**PROVED for translated offsets.** The preceding examples have a
dyadically periodic tail too long for the known mismatch theorem.
The following modification passes the [gap-bit mismatch test in
every fixed logarithmic rank band](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md)
as well. It still does not realize prime signs, for a different reason
given below.

Keep \(M,P\) as before, take \(h\ge2\), and put
\[
  t=(4^h-1)/3,\qquad r=2t,\qquad
  a=(r-2)P+1,\quad N=(t+1)P+a+1,\quad s=N-a,\quad u=P+2 .
\]
Thus \(t\) has ones at even bit positions below \(2h\), and \(r\)
at odd positions. Write \(\&\) for bitwise AND.
In row two, put a 1 at each index
\[
  (k-2)P,\quad 2\le k\le r+t,\qquad
  k>r\quad\text{or}\quad k\,\&\,t\ne0 .
\]
Put a 4 at the final index \(N-2=(r+t-1)P\) and zeros elsewhere.

The first 1 is at \(P\). There are \(r+t-2^h\) ones, an odd
number, since among \(k=0,\ldots,r\) exactly \(2^h\) have no
bit in common with \(t\), and \(k=1\) is omitted from the index
range. Start row one with \(P+1\) copies of 1. At its successive
unit transitions, alternate entering 2 and 3 until entering 4 at
the last one, followed by the final transition to zero. Each middle
block has length \(P\) or \(2P\), since all odd \(k\) in range
pass the pulse test. The last block of 4 has length \(P\).
All the signed increments above still work, using \(a=1\) just
in the initial ascent instructions and stretching middle blocks
by whole cycles as needed. The wheel and the cutoff are unchanged.

Let \(y=D^{P+1}g\). Each binary entry is the XOR over \(P\)
row-two entries and the last entry is 4. Thus \(y_i=1\) on
\(a\le i<a+tP\). For \(0\le i<a\) write
\(m=\lfloor(a-1-i)/P\rfloor\). Then
\[
       y_i=1-{\bf1}_{m\,\&\,t=0}.
\]
Indeed the unique potential pulse in that window has
\(k=2+\lceil i/P\rceil=r-m\). A number between 0 and \(r\)
uses only bits of \(r\) exactly when its complement in \(r\) does.
Now \(s-(P+1)=tP\), so for \(i<a\) the entry of row \(s\) is
the XOR of \(y_{i+jP}\) over binary submasks \(j\) of \(t\).
The constant ones cancel. Exactly one term has \(j\le m\)
and \((m-j)\,\&\,t=0\), namely \(j=m\,\&\,t\). This is the unique
split of \(m\) into disjoint bits on and off the mask \(t\).
Hence \(D^s g=1^{[a]}3\). The same direct route, first-failure
and record conclusions follow. In particular \(a/N\to2/3\).
Choosing \(h=\lfloor 2M/\log 4\rfloor\) and the least possible
\(P\) retains \(\log N\sim2M\), \(u\asymp\log N\) and the
physical span estimate.

### Why no sublinear-power period works in a fixed power band

For this choice of scale write \(b_i=g_i\bmod2\) and
\(x_i=b_i\oplus b_{i+2}\), the parity of row two. Fix
\(0\le\lambda<\nu\le1\) and \(\delta>0\). For all large words
and every integer \(1\le Q\le N^{\nu-\delta}\), there are two
distinct bits \(b_i\ne b_{i+Q}\) with both indices in
\([N^\lambda,N^\nu]\). It suffices to find a mismatch in \(x\)
with room for two extra sites. Work at the pulse sites
\((k-2)P\) with \(k\asymp N^\nu/P\), far enough below \(r\)
and the right band edge. If \(P\nmid Q\), take \(k\) odd. One
endpoint is a pulse and the other is off the grid.

Otherwise put \(Q=qP\), \(j=v_2(q)\) and choose an odd-position
bit \(K=2\cdot4^e\) in
\([N^\nu/(64P),N^\nu/(16P)]\). Then \(q=o(K)\) uniformly.
If \(j\) is even, take \(k=K\). It has no bit in common with \(t\),
while \(k+q\) has its \(j\)th bit set. If \(j\) is odd, choose
between \(k=K\) and \(k=K+2^j\). Both use only odd-position bits.
Adding \(q\) sets bit \(j+1\) in exactly one of the results, by
the carry out of bit \(j\). All the positions involved lie inside
the band and \(k+q<r\). This proves the gap-bit assertion.

### A remaining arithmetic veto

There is a visible bias modulo 4. All pulses are at even indices,
so \(b_i=0\) at every odd index, while the even bits switch at
each pulse. In terms of consecutive odd vertices the sign
\(\chi_4\) flips exactly across the gaps with bit 1. Between
pulses the even-bit states last \(P/2\) or \(P\) even sites,
both even numbers. Thus on the constant-sign blocks the sign
is always the same, and on the blocks with alternating gap bits
the signs cancel over each four consecutive vertices. More precisely,
partition the gap indices into blocks from one pulse index plus two
up to but excluding the next pulse index plus two. Each such block
has length \(P\) or \(2P\), begins at an even index, and leaves
the sign at its start unchanged at the next block start. At least
a third of the indices apart from \(O(P)\) boundary sites belong
to constant-sign blocks, by alternation of the two states. A sum
of signs over the vertices therefore has magnitude at least
\(N/3-O(P)\). This is impossible for actual primes by the prime
number theorem in progressions. The example separates a shift
mismatch from cancellation in a prime residue class.

## Exact checks

Run the [checker](../04-computation/experiments/gilbreath_eight_orientation_hostile.py)
from the repository root.

    python3 04-computation/experiments/gilbreath_eight_orientation_hostile.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation_hostile.py

**FINITE-EXACT.** Both modes verify 135 full integer triangles with
\(M=14,30,\ldots,126\), \(P\in\{16,32,64,128\}\) subject to \(P\ge M+2\),
\(\ell=1,2,5\) and \(a=1,5,P-3\). The complete wheel supersets are
checked for all 167 odd primes below 1,000. Direct offsets for
\(M=1470,P=2048,\ell=1,a=5\) pass 3, 5 and 7 simultaneously and
cover all classes modulo 11.

The extended mask construction is checked by six more full triangles
with \(h=2,3\) and \((M,P)=(14,16),(30,32),(46,64)\).
They include a check against every shift \(1\le Q<N/8\) on the first
\(a\) bits and a direct mod-four sign sum. The
[eight-class test](gilbreath-orientation-phase-rank.md) eliminates both
families on actual late prime intervals already at depth two.
