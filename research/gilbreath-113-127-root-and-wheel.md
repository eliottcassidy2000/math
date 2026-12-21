# The two contacts of 113 to 127, the next wheel gap 56 and the lost sign

**PROVED with finite-exact residue tests.** The same half-gap seven
feeds both contacts of the [opposite staircase](gilbreath_opposite_staircases_causal_source_exception_20261213.md).
At the turned contact it has zero linear Pascal coefficient. Its
effect on the next bit has unbounded Boolean degree on an explicit
family of admissible tapes. The statement concerns a local cone with
a variable central gap. The actual prime prefix is fixed.

## Keep the flanks, move one gap

Start from
\[
  79,83,89,97,101,103,107,109,113
\]
and append \(P,P+4,P+10,P+12,P+22\) where \(P=113+2H\)
and \(H\) is a positive integer. The actual gap is \(H=7\).
Writing an odd value as \(2z+1\) gives the move from 56 to 63.
The intermediate address 61 gives 123, a multiple of three.
The [Chan–Pak transitions](chanpak-61-63-rooted-transition.md)
use 61, 63, 113 and 127 as actual path counts, with two different
packing gains of fourteen. Here the operation is on prime offsets.

First allow common translation. Wheel admissibility means that for
each prime the fourteen sites miss some residue. Equivalently one
can avoid zero at all sites simultaneously for every finite list of
primes, by CRT. The **exact** allowed values are
\[
              H=7+21u+30v+105w,\qquad
              u,v\in\{0,1\},\quad w\ge0 .
\]
Modulo 2 all sites agree. Modulo 3, 5, 7 the allowed residues of
\(H\) are \(\{1\},\{2,3\},\{0,2\}\), respectively. For 11 and 13
the maximum numbers occupied are 10 and 11 over all residues of
\(H\). Larger primes are automatic. Combining the sets gives the
formula. Hence **56** is the second possible full gap after 14
under this test.

Restoring the actual left endpoint changes the answer. At \(H=28\)
the proposed first site is \(169=13^2\), and at \(37\) it is
\(187=11\cdot17\). At \(58\) the right block \(229,233,239,241,251\)
is again five consecutive primes. Thus **116** is the next full
separation with both flanks genuine at this root. It skips primes
inside the central interval. Requiring that interval itself to be
a prime gap leaves only 14. These are three different predicates.

## The one absolute value that changes the bit

Use the half-gap row beginning at column 20 with column zero at
\(3\to5\). It is
\[
             (2,3,4,2,1,2,1,2,H,2,3,1,5).
\]
For \(H\ge7\), adjacent absolute differences give the following.
Through row six the variable entries are \(H-c\) with the successive
lists of \(c\)'s equal to \(22,33,3334,35,336,437\) in digit notation,
so all the signs taken there are valid. The last three rows are
\[
\begin{aligned}
 D^6&=(0,1,H-4,0,H-3,1,H-7),\\
 D^7&=(1,H-5,H-4,H-3,H-4,|H-8|),\\
 D^8&=(H-6,1,1,1,H-4-|H-8|).
\end{aligned}
\]
In \((i,t)\) coordinates the straight contact \((21,7)\) sees
\(H-5\). The turned contact \((24,8)\) sees 2 at \(H=7\) and 4
at every larger integer. The corner \((20,8)\) is binary just at
\(H=7\). Both contacts have height two only at the actual prime gap.

At the turned cell the variable sits at offset four, and
\(\binom84=70\) is even. Parity loses it, consistent with the
[Pascal shadow and stabilization](gilbreath_hot_gap_pascal_shadow_exact_stabilization_threshold.md).
But bit one, counting from bit zero, is the indicator of \(H=7\).
On the full parameter cube above with \(0\le w<2^r\) its Boolean
polynomial is exactly
\[
                 (1+u)(1+v)\prod_{i=0}^{r-1}(1+w_i).
\]
It has degree \(r+2\) in these coordinates by uniqueness of the
multilinear form. This degree counts the bits of the **input
parameter**, with depth fixed at eight. It gives no degree lower
bound in the depth for actual-prime tapes.

## Two hostile controls

Fix any finite list of endpoint moduli, any required number of
low input bits, and any cube dimension \(r\). Take \(L\) divisible
by 105, by each modulus and by the required power of two. Replacing
\(H\) by \(7+Lw\) leaves all endpoint residues and low input bits
unchanged, and preserves wheel admissibility. The second output bit
is still the degree-\(r\) all-zero indicator. This uses arbitrarily
large gaps, outside the bounded bands of the
[seven-panel mod-15 result](hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md).

For a finite control keep actual consecutive prime flanks and put
\[
                    H=7+14954016u+19532760v,\qquad u,v\in\{0,1\}.
\]
The increments reduce to 21 and 30 modulo 105, and both vanish
modulo eight. The right blocks start at \(127,29908159,39065647,
68973679\). Trial division checks the required five consecutive
primes on each. Thus even with these flanks and identical half-gaps
modulo eight the next output bit is \((1+u)(1+v)\).
In three of these four examples the central jump skips primes.
They pinpoint the lost hypothesis and do not contradict Gilbreath.

The [checker](../04-computation/experiments/gilbreath_113_127_root.py)
enumerates the six small wheels, tests fixed flanks through \(H=58\),
folds through \(H=217\), and verifies all four prime blocks.

    python3 -B 04-computation/experiments/gilbreath_113_127_root.py
