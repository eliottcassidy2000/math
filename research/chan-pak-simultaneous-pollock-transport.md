# All nine residues on one corrected parent, with arbitrary higher digits

**PROVED.** Write \(G\) for the number of Hamiltonian paths of a
transitive spine with one apex beating its one sites. At every rung
\[
 a=(7\cdot3^k-1)/2,\qquad A=192a+74,\quad B=320a+115,\qquad
 E=F(a)=45a(3a+1)/2-1
\]
and for **every** positive integer \(M\) the following is possible.

* Construct \(M\) pairs of strong tournaments of a common order,
  both words in each pair starting with \(A\) and ending with
  \(\overline B\) (reverse complement). The two counts are
  \(G,H=G-E\), differing by at most eight changed apex contacts.
  The corrected counts \(H\) run once through the odd classes
  modulo \(2M\).
* On **each** corrected board make nine alternative extensions by
  two vertices. Their actual counts run once through the nine classes
  modulo nine. Over the \(M\) parents they give every odd class modulo
  \(18M\) exactly once. The same edits on the uncorrected boards give
  the same outputs increased by exactly \(9E\).
* If the corrected ends may change, a second construction gives
  \(M\) parents with three consecutive odd outputs per parent,
  together representing the odd classes modulo \(6M\) exactly once.

For example \(M=3^j\) in the first construction gives every string
of \(j+2\) low ternary digits. Only the last two digits come from
the two-vertex edit. The earlier digits select the parent.
This distinction separates the result from a full tree of resets.

## Nine edits in 25 positions

In the [fixed-ends subtraction](chan-pak-prescribed-subtraction-at-fixed-ends.md)
take the words \(UW\overline V\) and \(UZ\overline V\) with
\[
          U=U_0+vt,\qquad V=V_0+ut,\qquad t\ \text{even}.
\]
Here \(u,v\) are odd, of lengths \(d,d-1\), respectively, and
\(d=|W|=|Z|\). The central difference stays equal to \(E\)
for all \(t\). Require the end of \(U\) to be
\[
              S=\texttt{0010100110010110011010110}.
\]
This fixes the low 25 bits of \(t\) since \(v\) is odd.
The solution is even. Any prescribed further finite number of low
bits is compatible with both outside words by the strict overlap
in that proof.

Number positions of \(S\) from zero. At each indicated starting
position replace two bits by a cyclic triangle, the apex beating
as many of its sites as the two-bit binary value. Direct all
ordinary interblock arcs forward. In each pair of replacements
one can retain an oriented edge with exactly the two original
contacts in each triangle. Thus every extension contains the
same labeled parent. Strong connectivity follows by traversing
the blocks in order from the apex and returning to it.

| residue \(i\) | starting positions | pairs |
|---:|---|---|
|0|5, 15|00 and 00|
|1|14, 16|10 and 01|
|2|19, 21|01 and 01|
|3|5, 12|00 and 01|
|4|8, 10|10 and 01|
|5|10, 12|01 and 01|
|6|3, 15|01 and 00|
|7|4, 6|10 and 01|
|8|1, 3|01 and 01|

The [binary collapse identity](chan-pak-binary-collapse-of-triangle-blocks.md)
gives the new counts \(9H+D_i(U)\). For an adjacent pair of
triangles use \(p\) for the prefix preceding both, \(I=p\bmod2\),
and \(J\) indicating a zero immediately after both. The corrections
for 0101 and 1001 are respectively
\[
              45p+14-3I-6J,\qquad 27p+16+3I-6J.
\]
In the separated cases 00 contributes zero, and 01 contributes
\(3(3p+2-I-2J)\) with the prefix and following bit of that single pair.
Indeed the correction of a uniform 00 block vanishes in all three
lines of the collapse identity. These formulas verify \(D_i\equiv
i\bmod9\) directly. All coefficients of the varying prefixes are
multiples of nine. Holding \(U\) fixed modulo \(2^{25}\cdot2M\)
therefore holds each \(D_i\) fixed modulo \(18M\). All corrections
are even. Identical prefixes give identical corrections on both
parent words.

## A change of spacing that preserves the subtraction

We prove the stronger control of \(H\) needed above. Write
\(2M=2^r q\) with \(q\) odd and \(r\ge1\).
Take \(P>r\) a multiple of the order of two modulo \(q\), using
order one for \(q=1\). Start with the fixed low bits of \(t\).
Above the digits of both resulting low addresses and above
position \(25+r\), reserve isolated pairs of set bits of \(t\).
They write two identical copies of \(v\) in \(U\) and two of \(u\)
in \(V\), each padded to \(d\) bits. The upper copy stays fixed.
The lower has two possible positions, leaving a gap of \(g+P\)
or \(g\) zeros below the upper copy. Leave at least \(r+1\) clear
places between distinct pairs, and between these and any fixed
data, even in their closest positions. This avoids all binary
carries. Choose one common high part of \(t\) to ensure both
outside words. Indeed the overlap interval has unbounded length
and thus eventually contains a whole aligned dyadic interval
for the reserved digits.

Moving to the shorter gap preserves \(U,V\bmod 2^{25}\cdot2M\).
Thus in the three-part count (1) of the fixed-ends proof, only
the internal counts of the two addresses can affect \(H\bmod2M\).
For either address \(x\) write
\[
 G(x)=1+x-(x\bmod2)-
 \sum_{\substack{i<j\\ x_i=x_j=1}} (2^{j-i-1}+[j=i+1]).
\]
This is the [pair identity](chan-pak-pollock-parent-witnesses.md).
Modulo \(q\) every exponential weight is unchanged since moved
positions shift by \(P\) without changing order. Modulo \(2^r\)
all interactions across the reserved external gaps vanish. Within
each copy nothing changes.

* Use \(q-1\) pairs with \(g=0\). Closing one creates exactly
  one new adjacency of ones, in \(V\), since \(u\) begins and
  ends in one and the padded \(v\) begins in zero. Thus \(H\)
  changes by \(-1\bmod q\). Closing the first \(j\) of these
  pairs selects any residue modulo \(q\).
* For each \(g=1,\ldots,r-1\) use one more pair. No adjacency
  changes, so \(H\bmod q\) stays fixed. In the short position
  just one interaction is at distance \(g+1\), in \(V\).
  It contributes \(-2^g\), and all remaining *changed*
  interactions are divisible by \(2^{g+1}\). Consequently this
  choice toggles bit \(g\) without changing any lower bit.

After the odd selection, proceed in increasing \(g\). All counts
are odd, so this gives all \(q2^{r-1}=M\) possibilities modulo
\(2M\) exactly once. For fixed \(i\), adding \(D_i\) to \(9H\)
now gives every odd class congruent to \(i\bmod9\) modulo \(18M\).
This proves the first two assertions. It also works with arbitrary
fixed ends and even difference by using the general masks in the
fixed-ends proof, with no eight-contact guarantee.

## Consecutive odd outputs with different ends

The same spacing argument works inside the
[signed block construction](chan-pak-pollock-parent-witnesses.md).
Begin with its fixed block string that gives the desired exact
difference, using a ratio from its six-ratio cover and orienting
the corrected ends for a triple. Now in a separate region put a
positive and a negative block in each spacing pair. In both words
each block begins and ends in one. Move the second block by \(P\)
in both words together, keeping the total length fixed by moving
zeros across it. Gaps outside each pair again exceed \(r\).
Each pair has total signed correction zero for every spacing,
so (4) in that construction preserves \(G-H=E\) exactly.

On the corrected board the pair argument now runs within the
**one** full word. Its binary value stays fixed modulo \(2M\).
There is one new adjacency at gap zero and one nearest interaction
at positive gap \(g\), as required. Thus \(H\) again covers every
odd class modulo \(2M\). The fixed prefix pair gives the same
three corrections for every board, either \((-2,0,2)\) or
\((0,2,4)\), added to \(3H\). The three choices distinguish
the residues modulo three. Consequently these \(3M\) outputs
cover the odd classes modulo \(6M\) once each. This conclusion
holds for every fixed pair of input ends and even difference.

## What this proves about the quotient

For a prescribed odd \(N\) the first construction gives a real
output \(N+18Mj\) with integer \(j\). Taking \(M\) larger changes
the size of the realizing board. The proof gives no inequality
\(|18Mj|<18M\). In fact the
[sparse-contact bound](chan-pak-sparse-apex-edits-limit-exact-heights.md)
shows that the first construction, even over all rungs and all
moduli, misses almost every prime. Its obstruction applies before
any restriction to the displayed nine positions.

The second construction avoids the small-contact hypothesis as a
requirement. Its particular spacing proof spends at least one
pair of long blocks per odd-modulus increment. There is no
claim that this gives arbitrary heights. For actual iterations see
the [signed reset](chan-pak-pollock-branch-reset.md) and the
[three-way carry construction](chan-pak-expanded-ternary-carries.md).
No proof of [Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
follows. In a different direction, the
[two-apex construction](chan-pak-spliced-independent-apices.md)
has four independent input letters per ternary growth step. Whether
one can retain that freedom together with these prescribed differences
is **OPEN**.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_simultaneous_pollock_transport.py)
tests the two readings at \(a=3,10,31,94\) for \(M=1,3,4,7,12,16,27,40\)
and at \(a=3,M=81\), including all 729 odd classes modulo 1458.
It counts each of the nine edits directly by path splitting on both
base words for each test, then checks the corrections on every
spacing selection. It tests the second construction at \(E=2\)
with outside parameters \(41,37\) and \(M=3,4,12,20\).

    python3 -B 04-computation/experiments/chan_pak_simultaneous_pollock_transport.py
