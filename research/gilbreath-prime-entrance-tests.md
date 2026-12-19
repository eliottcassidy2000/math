# A competing entrance has to change the later winner

**PROVED with the linked prime inputs.** Consider the actual
\(6\to4\to3\to2\) branch at a hypothetical late first failure.
Keep the ordered bins \(6k_i\pm1\) in its terminal cone. Allow a
second choice of signs, a different opening from a source at most
seven, and arbitrary turns before the two paths agree. Require the
same entrance into three, meaning the same **row and position**
of the first three. The side carrying the four can change.

Let \(X\) be the final prime, \(u\) the entrance date, \(Y\) the
span in prime value of the actual four's \(u+1\) vertices. Suppose
a **distinct** reconstruction passes the prime tests through
\(Z\), meaning every reconstructed vertex exceeds three and has
no prime divisor at most \(Z\), with \(5\le Z\le X^{1/100}\).
If the two paths agree from row \(k\ge u\) through the final
three, then
\[
  \boxed{\quad k+1\gg u\log Z,\qquad
       Y\gg u\log u\log\min(Z,u).\quad}                         \tag{1}
\]
In particular, at \(Z=X^{1/100}\) the two paths cannot agree from
any date \(k=o(u\log X)\). The second bound separately requires
\[
                  u\ll X^{21/40}/(\log X)^2 .                   \tag{2}
\]
The constants are uniform over all entrance dates and locations.
[With the position allowed to change](#different-entrance-positions-and-doubling),
a different opening type still requires \(k\ge2u-O(1+u/\log Z)\).
The last disagreement also obeys a binary weight bound.
The bound (2) applies **only if there is a competing lift**.
The single actual path is still allowed the wider range
\(u\ll X^{21/40}/\log X\).

The distinction is important. The
[separated competitors](gilbreath-terminal-parity-spread.md)
are paths in one triangle which can all reconstruct the same signs.
The obstruction here applies to two **different sign words**.
For two genuinely consecutive prime lists in exactly the same bins,
internal uniqueness follows immediately from adjacency. This test
also applies to lists that need only pass a partial sieve and need
not be consecutive in it.

## Two clocks for the same set of changed signs

Use \(q_0=3,q_1=5,\ldots\), half-gaps \((q_{i+1}-q_i)/2\),
adjacent absolute difference \(D\), and first nonbinary wall
depth \(N\) as in the [three-decrease bound](gilbreath-three-decreases.md).
Let \(s<N\) be the last earlier wall one and put \(X=q_{N+1}\).
Relabel the last \(M=s+2\) vertices \(q_{N-s},\ldots,q_{N+1}\)
as \(p_0,\ldots,p_{M-1}\), with half-gaps \(g\). Their apex in
row \(s\) is three. We use \(u\gg\log\log N\), hence \(u\ge5\)
eventually, and \(s=N^{1-o(1)}\).
Write
\[
          p_i=6b_i-1+2z_i,\quad
          p'_i=6b_i-1+2z'_i,\quad
          \delta_i=z_i\oplus z'_i,\qquad z_i,z'_i\in\{0,1\}.
\]
Require the new list to increase strictly. Its half-gaps are
\(g'\). The two larger-parent paths through the common entrance
remain at three from \(u\) through \(s\). We write \(j,j'\)
for the positions of the fours in row \(u-1\), allowing either
parent of this entrance. More explicitly, the competing path must
enter three from a higher value at \(u\), have top source at most
seven, and have no vertex divisible by five in its opening core.
Those hypotheses imply it enters from four, as shown below.
For the robust count below the other vertices need not pass the
sieve.

### The short period in the overlap

Along a free stretch of height \(h\), enlarge the initial marked
site one parent at a time. Each new extreme passes up to sign modulo
\(h\) through folds against multiples of \(h\) to the zero sibling,
so all entries on that initial cut are multiples of \(h\). Applying
this at height three gives \(D^u g'\equiv0\pmod3\) throughout
the cone. Thus \(D^{u-1}g'\) is constant modulo three, with the
same assertion for \(g\).

To identify that residue, use the
[local small-source test](gilbreath-terminal-parity-spread.md#what-the-actual-larger-parents-reconstruct).
The competing winner stays at least four through \(u-1\), since
three is first reached at \(u\). Its first height after the top
is at most five. A six would require the pair \((7,1)\), two
equal nonzero prime steps modulo three, which is impossible.
A five from \((7,2)\) cannot persist in row two, since a free
step would repeat one of those gaps, again impossible modulo
three. A five from \((6,1)\) cannot persist in row three, since
then four supporting gaps would all be one modulo five by
zero-payment divisibility. The five vertices would hit zero
modulo five. A four from \((5,1)\) cannot persist in row two by
the same repeat test modulo three. All pairs may be reversed.
Thus the rival reaches four by a date \(r\le3\), stays there
until \(u-1\), and pays one into three. In particular
\(D^{u-1}g'\equiv1\pmod3\), the same strip as the true list.

The actual \(u\)-gap core has \(g_i\equiv2\pmod4\), and the
rival core has \(D^r g'\equiv0\pmod4\). Their vertex overlap
has length \(L\ge u\) since \(|j-j'|\le1\). With \(S\) forward
shift and \(\Delta=1+S\) over \(\mathbf F_2\), gap parities
differ by \(\Delta\delta\). Hence on the overlap
\[
           \Delta^{r+1}\delta=0,\qquad
           \Delta^4\delta=(1+S^4)\delta=0 .
\]
The overlap contains a changed sign. Otherwise \(u\) consecutive
signs agree, forcing equality throughout. Indeed, a single new
extreme sign changes the new extreme gap by one and every fold
takes neighboring integers to neighboring integers. The two new
apices cannot both be one modulo three. Apply this
[decoder](gilbreath-six-collatz.md#one-new-sign-or-rejection)
toward both ends. Consequently at least \(\lfloor L/4\rfloor\)
overlap vertices change. Each change replaces an actual prime
by one of its two neighbors at distance two.

**Same position of the four.** When \(j=j'\), only the opening
\(7\to5\to4\) can give a distinct lift. The true core contains
no repeated bin, since equal bins force a half-gap one. Thus the
rival cannot use the pair \((6,1)\). An immediate four from
\((7,3)\) would give \(g'_i\equiv3\pmod4\) throughout, hence
\(g'_i-g_i=1\) at every index since the absolute difference is at
most two. Their sum telescopes to a number of absolute value at
most two. An immediate four from \((6,2)\) gives identical gaps
and identical signs, since the two forces a sign change. For the
remaining opening \(Dg'\equiv1\pmod4\) on the core, by
divisibility of the second row by four and the marked five.
Thus \(\Delta^2\delta=1\) and the flip word is a rotation
of \(0011\) repeated, of density one half up to rounding.

### The long period from agreement of the paths

Suppose all choices of larger parent from the final three back
to row \(k\) agree. On row \(k\), the two parity words in this
cone coincide. Start at the common marked three on that row.
Enlarge its interval in the order prescribed by the path. At each
step the new apex is odd and its binary Pascal expression includes
the new extreme with coefficient one. This determines its parity
from those already exposed.

It follows that \(\Delta^{k+1}\delta=0\) on the entire available
domain. Taking \(P\) to be the least dyadic integer at least
\(k+1\), Rule 90 gives period \(P\) for \(\delta\) on the full
terminal list. The changed positions in the overlap have distinct
residues modulo \(P\), since \(L\le u+1\le P\).
Each such residue occurs at least
\(\max(1,\lfloor M/P\rfloor)\) times. Therefore
\[
         \#\{i:\delta_i=1\}\ \ge\ \frac{Mu}{32(k+1)} .          \tag{3}
\]
This also works if all we know about the late path is equality
of the two cut parities on row \(k\). The assertion for \(k=s\)
uses just one observed copy.

## The prime cost of changing a sign

On an arbitrary interval of length \(H\) the number of actual primes
\(p\) for which one of \(p-2,p+2\) has no prime divisor at most
\(Z\ge5\) is
\[
                 \ll \frac H{\log H\,\log\min(Z,H)}             \tag{4}
\]
for large \(H\). Here is an elementary weighted upper sieve, adapting
the [one-coordinate square](gilbreath-rough-affine-obstruction.md#transferring-the-rough-composites).

Fix one sign. Set \(R=H^{1/100}\), \(V=\min(Z,R)\) and discard
the \(O(R)\) possible small primes. For odd primes \(l\le R\),
forbid zero modulo \(l\), and also the residue making the neighbor
divisible by \(l\) if \(l\le V\). Let \(\nu(l)\) count these
one or two forbidden residues and set
\(a(l)=\nu(l)/l,\ h(l)=a(l)/(1-a(l))\), extended multiplicatively
to odd squarefree numbers. Use only such numbers through \(R\)
in the sums
\[
 G=\sum_j h(j),\qquad
 \lambda_d=\frac{1}{a(d)G}
       \sum_{d\mid j}\mu(j/d)\mu(j)h(j).
\]
Then \(\lambda_1=1\), \(|\lambda_d|\le R\). For an integer \(n\)
let \(d\) be eligible when every prime divisor of \(d\) detects a
forbidden residue of \(n\). The square of the sum of eligible
weights majorizes the indicator of surviving every test. By CRT
its interval sum is
\[
 H\sum_{d,e}\lambda_d\lambda_e a([d,e])+O(R^6)
       = H/G+O(R^6).
\]
The error follows from \(\nu([d,e])\le R^2\) per pair. The identity
uses \(1/a((d,e))=\sum_{j\mid(d,e)}1/h(j)\), followed by
\(\sum_{j\mid d}\lambda_d a(d)=\mu(j)h(j)/G\), where the last
sum runs over multiples \(d\) of the fixed \(j\).

Finally \(G\gg\log R\log V\). Sum \(1/(mn)\) over odd
\(m\le\sqrt R,n\le\sqrt V\), grouping by the squarefree
kernel of \(mn\), which is at most \(R\). At \(l>V\) the local
cost for positive total exponent is at most \(1/(l-1)=h(l)\).
At \(l\le V\) it is at most
\((1-1/l)^{-2}-1\le2/(l-2)=h(l)\). This gives (4).

For the true terminal list the numerical span is
\(H=X^{1-o(1)}\) since \(M=s+2=N^{1-o(1)}\). Moreover
\(H\ll M\log X\) by the [prime interval estimate](gilbreath-rough-affine-obstruction.md#a-common-missing-class-across-the-whole-group)
when its first vertex exceeds \(X/2\), or ordinary prime counting
on \([X/2,X]\) otherwise. Combining (3) and (4) shows that **at
least**
\[
                   \frac{Mu}{32(k+1)}-O(M/\log Z)               \tag{5}
\]
changed vertices of the proposed list have a divisor at most
\(Z\), even allowing such violations outside its opening core.
This proves the first part of (1).

On the actual core itself use (4) with \(H=Y\). There are already
at least \(\lfloor u/4\rfloor\) changed vertices there. Since
\(Y\ge2u\), the second part of (1) follows.
The true core has \(Y\ll X^{21/40}\) by the
[fixed-depth test](gilbreath-three-decreases.md#application-to-the-path)
at depth zero, since all its gaps are constant modulo four.
At power roughness this proves (2) when \(u\ge X^{21/80}\);
smaller \(u\) already satisfy it.

## Different entrance positions and doubling

Allow the position of the first three to change, keeping its
date \(u\). The preceding calculation has two further consequences.

**Changed opening.** If the rival's opening differs in type
from the direct \(6\to4\) (including the alternatives that pass
through five), agreement from row \(k\) requires
\[
                     k\ge 2u-O(1+u/\log Z).                    \tag{6}
\]
In fact the two fours in row \(u-1\) are ancestors of the same
row-\(k\) site. Their starts are at distance at most \(k-u+1\).
Hence the overlap of their vertex intervals has length
\(L\ge2u-k\). If \(L\ge4\) it contains a changed sign even when
there are fewer than \(u\) shared vertices. Indeed on the rival
core the entries of \(D^{r-1}g'\) all have the parity of the
height just before the first four, since \(D^r g'\) is divisible
by four. That height is five or seven. The actual core has even
gaps throughout. Identical signs on \(L\ge4\) vertices would
give an identical reading of order \(r-1\le2\) there.

As before, \(\delta\) has period four on the overlap and period
\(P\) on the full list. Now (3) holds with \(L\) replacing \(u\),
since \(\lfloor L/4\rfloor\ge L/8\). By (4),
\(2u-k\le L\ll(k+1)/\log Z\) if \(L\ge4\). For \(L<4\) already
\(k>2u-4\). Taking \(k<2u\) in the only nontrivial case gives
(6). This doubling is a consequence of the two moving supports
and the prime sieve. It uses no assertion about Collatz.
For two direct sixes the changed-sign argument on a short overlap
can fail. Equation (6) does not cover that case.

**Last disagreement.** For any two opening types suppose the
paths differ at some step above the common free stretch. More
precisely, let \(k>u\) be the least row from which they agree
through \(s\). At the shared three in row \(k\) the paths take
opposite parents between zero and three. Thus the two row-\((k-1)\)
parities differ somewhere. Since \(\Delta^{k+1}\delta=0\), this
forces \(\Delta^k\delta=1\) at every start where defined.
If \(w(k)\) counts binary ones, each of the \(M-k\) equations
uses precisely \(2^{w(k)}\) taps by Lucas's rule, and an altered
vertex occurs at most that many times. Therefore for \(k\le M/2\),
\[
  M/2\le M-k\le2^{w(k)}\#\{i:\delta_i=1\},\qquad
                   2^{w(k)}\gg\log Z.                          \tag{7}
\]
The last inequality uses (4). When \(Z\) grows, it excludes dyadic
last disagreements and any bounded number of set bits in this
range, even for a second direct six with a different entrance
position. No bound on the rival's opening height is needed in
(7) once both paths are free threes from \(u\) onward.

## Controls and the remaining implication

For \(u=6\) the two words of half-gaps
\[
  (3,6,6,6,2,6,10),\qquad(4,5,6,7,2,7,9)
\]
have the same bin steps \((1,2,2,2,1,2,3)\).
Their penultimate pairs are \((1,4)\) and \((4,1)\), both giving
three. Their combined vertex set can avoid one class modulo
every prime, with a common translation for both lists at every
finite wheel. This is a finite control without prime adjacency.

Even the subsequent winner can agree in the integer model. For
\(u=7\) take
\[
 (6,6,6,2,6,10,2,13,3,6,2),\quad
 (5,6,7,2,7,8,3,13,2,6,3).
\]
The bins again agree, the flip word is \((0110)^3\), and both
sixth rows are \((4,1,1,1,1)\), followed by the same free threes.
These words fail the joint wheel.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/gilbreath_prime_entrance_tests.py`.
The [checker](../04-computation/experiments/gilbreath_prime_entrance_tests.py)
tests both controls and all 4,095 binary words of lengths one
through twelve with odd apex. For lengths two through nine it
checks all 43,435 distinct unordered pairs with a common odd
apex at equal length, verifying the last disagreement identity
and 291,527 overlap bounds as the common cut varies. Separately
it enumerates every
opening of the five types above through the first three at
\(5\le u\le9\), in both directions, retaining words whose vertices
omit a class at every prime. At each extension the unknown
extreme must give the prescribed sibling through a list of folds.
Reversing each fold with center \(c\) sends a target \(x\) to all
nonnegative \(c\pm x\). The last choice must be positive.
This is exhaustive without an imposed bound on the new gap.
The independent forward calculation checks the winner.

| \(u\) | Retained words | Direct sixes | Distinct lifts paired with direct sixes | Pairs passing the joint wheel | Pairs with same four |
|---:|---:|---:|---:|---:|---:|
|5|358|30|0|0|0|
|6|1,258|82|4|4|0|
|7|5,074|292|4|4|0|
|8|24,540|1,206|8|6|0|
|9|150,596|7,032|18|18|16|

The final two columns are separate restrictions on the pairs.
The joint test uses primes through 19, since there are at most
22 vertices in a pair. Neither finite survival nor the existence
of many genuine paths forces a second lift of the actual prime
orientations. That implication remains **OPEN**.
