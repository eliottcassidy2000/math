# How many actual heights survive a prescribed difference?

**PROVED.** Let \(G(w)\) count Hamiltonian paths on a transitive
spine of length \(n\) with an apex beating its one sites.
Fix a nonzero vector \(s\in\{-1,0,1\}^n\) of support size \(k\).
For *any* integer \(E\), the number of ordered word pairs satisfying
\[
          w-w'=s,\qquad G(w)-G(w')=E
\]
is at most
\[
                      33\cdot 2^{\lfloor(n-k)/2\rfloor}.       \tag{1}
\]
There are no restrictions on the locations of the changes or on the
common background. The exponent is sharp even at \(k=1,E=2\).

This bounds the possible **starting counts** at a fixed difference.
The [fixed-start reversal estimate](../05-knowledge/results/chan_pak_fixed_start_multiflip_sparse_spectrum_20261210.md)
instead fixes the starting count and bounds gains. The
[single-contact construction](../05-knowledge/results/chanpak_apex_flip_local_global_20261122/README.md)
shows why congruence and exact coverage need separate tests.
The [Pollock subtraction](chan-pak-prescribed-subtraction-at-fixed-ends.md)
uses at most eight changed contacts. We allow every pattern of that
size, including ones that change the two outside words.

## The two readings of a free bit

Number sites \(0,\ldots,n-1\). Put \(S=\{i:s_i\ne0\}\), and
let the other sites carry free bits \(x_i=w_i=w'_i\).
In the [weighted inversion identity](chan-pak-two-recursions-and-exact-counts.md),
free-free products cancel. For each free bit the coefficient in
\(G(w)-G(w')\) is \(-c_i\) where
\[
             c_i=\sum_{j\in S}s_j(2^{|j-i|-1}+[|j-i|=1]).
\]
Thus only one linear equation on the free bits remains. Define
\[
 A_i=\sum_{j\in S}s_j2^{i-j-1},\qquad
 B_i=\sum_{j\in S}s_j2^{j-i-1}.
\]
Neither sum vanishes, since its largest dyadic weight exceeds all
smaller ones together. From one site to the next \(A_i\) doubles
and \(B_i\) halves.

Give the free sites with \(|A_i|\ge |B_i|\) to the right group.
All others form the left group. We claim that **on either group**
there are at most 33 ways to make any prescribed partial sum
\(\sum c_i x_i\). This proves (1) by freely choosing the smaller
group. Reversing the sites exchanges \(A,B\), so it suffices to
handle any subset of the right group, including the empty one.

Let \(a=\min S,b=\max S\). For \(i<a\), the \(B\)-sum has
absolute value at least one by integrality and nonvanishing, whereas
\(|A_i|<1/2\). No such site is on the right. If \(a<i<b\)
is free, then
\[
              |A_i|,\ |B_i|\ \ge 1/2.                         \tag{2}
\]
For example in \(A_i\) the terms left of \(i\) form a nonzero
integer, and the terms to its right sum in absolute value to less
than \(1/2\). This observation is important for patterns with long
signed cancellations. The pattern \(+,-,\dots,-,+\) has both
unscaled signed binary readings equal to three for any positive
number of interior minuses. It has no free site inside.

For such an interior right site, adding the two geometric readings
introduces unwanted weights totaling less than one, and there are
at most two adjacent bonuses. Hence
\[
            |c_i-A_i|\le |B_i|+3\le 7|B_i|.
\]
For \(i>b\) the \(A_i\) reading is exact except possibly a bonus
of absolute value one at \(b+1\). If the chosen right subset is
nonempty with least index \(i_0\), put \(L=|A_{i_0}|\ge1/2\).
Summing the geometric bound gives
\[
      \sum_i |c_i-A_i|\le14|B_{i_0}|+1\le16L.
\]
The ideal partial sums are distinct signed multiples of \(L\),
since the positions in \(\sum 2^{i-i_0}x_i\) are distinct. At most
33 multiples lie within \(16L\) of the prescribed partial sum.
This proves the claim.

For sharpness take \(n=2h+1\), vary \(2^{h-1}\le u<2^h-2\),
and compare \(u\,1\,\overline{u+2}\) with
\(u\,0\,\overline{u+2}\), using ordinary binary and reverse
complement. The exponential weights give \(u+2-u=2\) and
the adjacent bonuses cancel by parity. Both words give strong
tournaments. This yields \(2^{h-1}-2\) pairs with the same sign
vector. The nonzero-vector hypothesis matters, since for \(s=0\)
all \(2^n\) words have difference zero.

## A limit on repeatedly using the Pollock subtraction

Take either word to be strong, starting with one and ending with zero,
and bound its count by \(X\). The outer inversion gives
\(2^{n-2}\le X\). For a fixed bound \(k\le K\) and one prescribed
difference, summing (1) over supports, signs and lengths gives
\[
                  O_K(\sqrt X (1+\log X)^K)
\]
possible pairs. Allowing \(k\le47n/500\) instead gives
\[
 33\cdot2^{n/2}\sum_{1\le j\le 47n/500}{n\choose j}2^{j/2}
       \le 33(n+1)2^{0.997n}.                                 \tag{3}
\]
Indeed \({n\choose j}\le2^{nH_2(j/n)}\) by the binomial theorem,
where \(H_2\) is binary entropy, increasing up to \(1/2\).
The inequality \(H_2(47/500)<0.45\) is an integer comparison
in the checker.

For the [ladder](chan-pak-pollock-and-the-ternary-ladder.md),
take \(G(w)-G(w')=F(a)>0\). If \(G(w)\le X\), there are only
\(O(\log(2X))\) possible rungs by quadratic growth in \(a\)
and geometric growth of \(a\). The same conclusion holds if
\(G(w')\le X\) and both words are strong, since the two lengths
agree and \(G(w)=O(2^n)\) by the binary recurrence. Finally allow
**any** one or two disjoint two-bit triangle replacements on either
parent, including those giving
[all nine residues](chan-pak-simultaneous-pollock-transport.md).
There are \(O(n^2)\) placements. A parent is induced, so its count
cannot exceed that of its extension. Indeed each path extends by
inserting the next vertex at a legal cut, and restriction recovers
the original path.

Thus even across all rungs the possible **terminal** counts up to \(X\)
in this family number \(O(X^{0.997}(1+\log X)^4)\). They miss almost
all primes by the [prime number theorem](https://dlmf.nist.gov/27.12), and almost all odd integers.
If this is the required last stage of a recursion, no choice of earlier
states repairs that loss. The conclusion also holds for any polynomial
in \(n\) number of final choices with a corresponding change of the
logarithmic exponent.

The scope matters. A changed spine, additional apices, or a large
number of differing contacts need a new estimate. In particular the
[paired block construction](chan-pak-pollock-parent-witnesses.md)
allows changed ends and long strings of differences. The bound does
not settle its unrestricted spectrum or the Chan–Pak conjecture.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_sparse_apex_edits_limit_exact_heights.py)
compares the linear equation and direct recurrence on all \(4^n-2^n\)
distinct ordered pairs through \(n=9\), checks both error bounds,
and probes a long cancellation and the sharpness family.

    python3 -B 04-computation/experiments/chan_pak_sparse_apex_edits_limit_exact_heights.py

## A second bound when the corrected ends can move

**PROVED.** The preceding small-contact estimate need not apply to
the [paired block construction](chan-pak-pollock-parent-witnesses.md).
There is a different limitation even if one discards its entire
block language, retaining only the two address equations. For fixed
distinct positive odd \(p,q\), let \(t\) be the exponent of two in
\(p-q\). Allow every pair \(u,v\) of length \(m\) satisfying
\[
 p\,z(v)=q\,z(u),\qquad q\,z(v^R)=p\,z(u^R),
\]
where \(z\) is binary value and \(R\) reverses all positions. Write
\(m=(t+1)b+r,\ 0\le r<t+1\). Then the number of such pairs is at most
\[
                 \boxed{2^r(3\cdot2^{t-1})^b}.                \tag{4}
\]
The bound is independent of the sizes of \(p,q\) at fixed \(t\).

Read digits \(i,j\) of \(u,v\) from low to high, starting and ending
with integer carries \(c=e=0\), and update by
\[
              c'=(c+pj-qi)/2,\qquad e'=2e-pi+qj.
\]
The first equation on addresses makes the first carry integral at
each step by reducing modulo powers of two. The second carry equals
\(p\) times the remaining reversed binary fraction of the first word
minus \(q\) times that of the second. In particular \(-q<e<p\)
at every step. Conversely a return to zero verifies both equations.

For **even** \(c\), one must take \(j=i\). For **odd** \(c\),
\(j=1-i\). In this latter case the two candidate next values of
\(e\) are \(2e+q\) and \(2e-p\), separated by the entire width
of the open interval. At most one survives. This is where the
reverse equation costs a binary choice.

Examine any \(t+1\) successive positions from a given carry state.
If \(2^t\nmid c\), write \(s<t\) for the exponent of two in
\(c\). While the carry is even its update is
\((c+(p-q)i)/2\), so after exactly \(s\) positions it is odd
on every surviving branch. This gives at most \(2^t\) continuations.
If \(2^t\mid c\), the first \(t\) positions have \(j=i\), and
\[
 c_t=c/2^t+\frac{p-q}{2^t}\sum_{\ell=0}^{t-1}2^\ell i_\ell .
\]
Exactly half the formal input strings make \(c_t\) odd. Thus
at most \(2^{t-1}(1+2)\) extensions of length \(t+1\) survive,
even before requiring a final return. Iteration proves (4).
At \(p=q\) all identical words survive, explaining the exclusion.

For the six ratios of the finite cover and the \(3:5\) and \(5:7\)
comparisons, \(t\le3\) in either direction. Consequently even
the unrestricted simultaneous address equations admit only
\(O(12^{m/4})\) middle words, since \(12^{1/4}\) dominates the
other two growth factors. This applies also to the
[palindromic construction](chan-pak-expanded-ternary-carries.md).

Keep the displayed choices of outside integers from those constructions,
or allow only polynomially many choices in the total word length,
counting the possible rungs as well. Strongness gives
\(m\le n\le 2+\log_2 X\) for a parent of height at most \(X\).
The resulting terminal counts, even with polynomially many triangle
placements, number at most
\(O(X^{(\log_2 12)/4}(1+\log X)^C)\) for some fixed \(C\).
Here \((\log_2 12)/4<0.897\). This too misses almost every prime.
In particular varying the modulus in the
[spacing construction](chan-pak-simultaneous-pollock-transport.md)
cannot produce all targets. Exponentially many outside choices,
a growing set of valuations, or abandoning exact matching of the
two address products would require a different argument.

**FINITE-EXACT.** The checker compares the carry recursion against
direct integer multiplication for every width through ten and all
eight ratios in both orientations, and checks the one-block bound
for all starting carries for small odd \(p,q\).
