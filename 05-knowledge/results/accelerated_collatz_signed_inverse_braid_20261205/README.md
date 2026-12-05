# The signed accelerated inverse braid on paired modulo-three rows

This extends the [prior paired-row geometry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signed_collatz_rows_56_19_escape_20261204/README.md) and the [middle-out Chan–Pak selector](https://github.com/eliottcassidy2000/math/commit/17b4acc601abec82ffdec96471962a7e186c8996). For standard inverse-tree context see [Applegate–Lagarias](https://websites.umich.edu/~lagarias/doc/3x%2B1bound.pdf).

For sign \(\epsilon\in\{+1,-1\}\), put \(U_\epsilon(x)=(3x+\epsilon)/2^{v_2(3x+\epsilon)}\) on positive odds. Pair the naturals in rows \((3j+1,3j+2)\) and separate \(3j\). In one shortcut step on \(x=2j+1\), minus hits \(3j+1\) and plus hits \(3j+2\). Additional halvings flip the side modulo three. If the entire power of two removed is \(2^a\), the new side is \(\epsilon(-1)^a\bmod3\). Thus the zero rail is never a target of an accelerated odd arrow. Starts on it matter for their first edge only; every periodic orbit and all subsequent odd-to-odd dynamics stay on the two paired rails.

## Read the two signs simultaneously backward

Fix an odd target \(y\) prime to 3, and let \(s\in\{1,-1\}\) represent its residue modulo 3. At each exponent \(a\ge1\), exactly one sign has an integral inverse:
\[
\epsilon_a=s(-1)^a,\qquad x_a=(2^a y-\epsilon_a)/3.
\]
Each \(x_a\) is positive odd, and \(U_{\epsilon_a}(x_a)=y\) with exact division exponent a. The signs alternate, and the source sequence has exact recurrences
\[
x_{a+1}=2x_a+\epsilon_a,\qquad x_{a+2}=4x_a+\epsilon_a,\qquad
x_{a+3}=8x_a+3\epsilon_a.
\]
In particular a pair of consecutive entries gives an exact relation between a plus source and a minus source mapping to the very same y, not an assertion about equal starting numbers.

**Exact depth sieve.** For any \(r\ge1\), \(3^r\mid x_a\) iff
\[
(-2)^a y\equiv s\pmod{3^{r+1}}.
\]
The element \(-2=1-3\) generates the \(3^r\)-element subgroup of units congruent to 1 modulo 3 in this ring. Indeed \(v_3((-2)^k-1)=1+v_3(k)\), by lifting the exponent or expanding by powers of three. Therefore the rejected exponents are **exactly one class modulo \(3^r\)** for every y. In particular one entry out of every three is on the discarded rail. For comparison with a fixed sign, restrict a to one parity; exactly one among its first three eligible exponents is discarded.

It follows that every y has one surviving consecutive pair with first exponent \(a\in\{1,2,3\}\), and exactly one such start per period of three. This produces one genuine inverse on each sign, both at most \((16y+1)/3\), regardless of the row. The exponent-four bound is sharp: for y=11, the exponent-two entry is discarded, while exponents three and four give 29 and 59 and the earlier adjacent starts fail. In particular \(59=(16\cdot11+1)/3\). For fixed sign alone every y has exactly two allowed inverse exponents in \(\{1,\ldots,6\}\) after deleting the zero rail. Hence iterating only those inverse edges gives exactly \(2^d\) distinct sources at depth d for each fixed sign: distinct inverse words cannot share a source at the same depth, because the forward map and its division exponent at each vertex are deterministic. Repetitions across different depths are not ruled out. This provides guaranteed bounded inverse branching, not coverage of all starts.

Examples: at target 7 the first four sources on the combined rails are \(5_-,9_+,19_-,37_+\). Delete 9 and keep the pair 19,37. At target 21 neither sign has any accelerated odd predecessor. This is a precise distinction between 7 and 21 in the arithmetic graph; it cannot by itself explain why both counts fail in tournaments.

## A proof obstruction for finite row clocks

For any depth k and any odd modulus \(M\) divisible by 3, choose \(x=-\epsilon+M2^{k+1}t\) for positive t. Then through the first k odd steps all division exponents equal one, and
\[
x_j=-\epsilon+M\,3^j2^{k+1-j}t,\quad 0\le j\le k.
\]
All these numbers are odd and lie in the same residue \(-\epsilon\bmod M\), yet strictly increase. This also works for even tag moduli: use M divisible by the required modulus and 3, absorbing its powers of two. For odd M the template \(x\equiv-\epsilon\bmod M\), exact a=1 for k steps, has least positive nonfixed start \(M2^{k+1}-\epsilon\), by CRT and the necessity of \(v_2(x+\epsilon)\ge k+1\).

More broadly, no finite coloring of the positive odd integers admits a real-valued potential that strictly decreases at every nonfixed accelerated step and is strictly increasing with x within each color. Arbitrarily long increasing segments force two positions with the same color by pigeonhole, contradicting the required decrease along the segment. Thus a proof cannot be a bounded residue clock of that type. It can still use a genuine long-range stopping event, an unbounded potential register, or compare intermediate states without requiring pointwise decrease. Choosing signs adaptively can force decline, as in the prior note, but is not a fixed-sign proof. No Collatz convergence result is claimed.
