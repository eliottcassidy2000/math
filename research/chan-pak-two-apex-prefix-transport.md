# Exact transport over the entire four-letter middle

**PROVED.** A fixed seven-vertex ordinary prefix gives a two-vertex
replacement of gain **six** on every two-apex continuation. A second
pair gives gain twelve. Both keep all four letters independent, and
both have a compulsory factor three. Dividing the counts by three
supplies no tournament realizer here.

There is also a restriction on gain two. With two *transitive*
outside words in each alternative and the same free middle of length
\(n\), any fixed nonzero gain occurs on at most
\(O(4^n 2^{-\lfloor n/32\rfloor})\) input words. This allows both
outside words to change. It also applies to a change of transitive
prefix before an arbitrary common terminal tournament, including the
[sevenfold splice](chan-pak-spliced-independent-apices.md).

## A constant contribution that survives the ternary expansion

Keep \(a\to b\). Letter \(2u+v\) denotes the wins of \(a,b\)
respectively against a site. All comparisons between ordinary blocks
go forward. Use seven initial sites numbered 0 through 6, with reverse
arcs encoded by mask 85298 in lexicographic pair order, low bit first.
Each has three outneighbors, each pair one common outneighbor.
Follow this block by the single letter 0 and then **any** word \(w\).
Use the following two choices of masks for apex wins over the block.

| Lower masks | Upper masks | Heights at empty \(w\) | Gain for all \(w\) |
|---|---|---|---:|
|11,116|13,114|11865,11871|6|
|11,11|13,13|7803,7815|12|

Only contacts of sites 1 and 2 change. A terminal zero can be
required after the free word to make every board strong. Indeed the
regular seven is strong by degree balance across cuts, both apices
enter it, and all earlier ordinary vertices reach the terminal zero
which beats both apices.

Use the [three-gap count](lagrange-chan-pak-two-apex-hankel-and-gilbreath-cut.md).
Fix either apex order \(\alpha,\beta\). Partition the ordinary prefix
through the guard into three ordered paths, allowing empty slots,
before, between and after the apices. Require that the first vertex
of each used second or third slot be beaten by the preceding apex.
Record whether each of the first two slots ends at an apex loss (good)
or an apex win (bad), with empty first slot good. Also distinguish
an empty second slot and record use of the third.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_two_apex_prefix_transport.py)
enumerates prefix paths by subsets, then assigns the guard.
The differences vanish except where both second and third slots are
used. There the differences by first and second last-site status
(good before bad) in the two orders are
\[
 \begin{array}{c|cc}
 &a,b&b,a\\\hline
 6&\begin{pmatrix}47&-31\\-31&15\end{pmatrix}
  &\begin{pmatrix}-41&25\\25&-9\end{pmatrix}\\
 12&\begin{pmatrix}6&-22\\10&6\end{pmatrix}
  &\begin{pmatrix}6&-22\\10&6\end{pmatrix}.
 \end{array}
\]
For each order all entries sum to zero. Thus continuations using both
first and second slots contribute zero to the difference. If exactly
one is used, pair with the other order, exchanging those two slot
names so the same apex is tested at the new last vertex. The first
matrix's good row sum plus the second's good column sum vanishes, and
vice versa. The only remaining assignment puts every new vertex in
the third slot. The two top left entries add to the claimed gain.

The upper prefix vectors are entrywise divisible by three, which
persists through all continuations. The guard matters. Replacing it by
1 with empty continuation gives gains 0 and 18. The checker also
compares with direct path dynamic programming and tests all free words
through length five.

    python3 -B 04-computation/experiments/chan_pak_two_apex_prefix_transport.py

## Why a transitive prefix is rigid

Let \(C\) be an ordinary prefix, with arbitrary internal arcs. Use
\(h=H(C)\), counting the empty path once. Let \(P_a,P_b\) count
ordered covers by two paths, first possibly empty, second starting
at a win of the indicated apex. Let \(F\) count ordered covers by
three paths, the second and third starting at wins of \(a,b\)
respectively. Exchanging their names leaves this count unchanged.
Assigning a new terminal ordinary vertex to a slot gives
\[
  h'=h,\quad P_a'=2P_a+uh,\quad P_b'=2P_b+vh,\quad
  F'=3F+uP_b+vP_a.
\]
For a transitive prefix \(h=1\) and the two \(P\)'s are precisely
the two binary words read as integers.

Split the free middle into \(x,y\) of lengths \(l=\lfloor n/2\rfloor\)
and \(m=n-l\). Write a star for reversing all arcs and order, including
complementing the contacts. With fixed ordinary outside blocks \(C,D\),
\[
  H(CxyD)=2F(Cx)F((yD)^*)+O(2^l3^m+3^l2^m).                \tag{1}
\]
Here \(H\) on the left includes both apices. When each slot receives
vertices from both sides the first and last checks separate across
the cut. The product allows the first left or last right slot empty,
but these and all missed configurations avoid some slot on one side,
giving the stated error by counting assignments. The fixed outside
blocks cost only constant factors.

Put \(\rho=2/3\). By iterating the recurrence,
\[
 F(Cx)/3^l=F(C)+P_b X+P_a Y+h Z,
\]
where \(X=\tfrac12\sum_{i=1}^l \rho^i u_i\), \(Y\) uses \(v_i\), and
\[
 Z=\tfrac12\sum_{j<i}\rho^i2^{-j}(u_i v_j+v_i u_j).
\]
Compare two fixed frames. Assume the transitive prefixes differ
in at least one binary value. Otherwise discard initial zeros (sources)
and use reversal if the transitive suffixes differ. If both ends agree
up to such padding, the gain vanishes identically.

## Few middle words can produce a bounded difference

Choose the middle uniformly and put \(k=\lfloor l/16\rfloor\).
Condition first on the suffix \(y\). Except on probability at most
\(2^{1-k}\), its reversed complemented reading has a first-apex win
in its first \(k\) letters and a second-apex win in the next \(k\).
Hence \(R=F((yD)^*)/3^m\ge3^{-2k}\), by assigning these first
\(2k\) letters explicitly and then using the recurrence. Write
\(R'\) for the other frame. By (1), any bounded gain forces
\[
 |\delta+\alpha X+\beta Y+\gamma Z|\ll \rho^l
\]
with coefficients given by
\(R(F,P_b,P_a,1)-R'(F',P'_b,P'_a,1)\), using primes for
the second prefix. The two triples \((P_b,P_a,1)\) and
\((P'_b,P'_a,1)\) are independent. Thus the maximum absolute value
of the last three coefficients is at least a fixed positive multiple
of \(3^{-2k}\). Divide by that maximum. The tolerance becomes
\(O(3^{2k}\rho^l)\). Interchange \(u,v\) if needed so that
\(\max(|\alpha|,|\gamma|)=1\) after normalization.

Fix all \(v_i\), writing \(V=\sum 2^{-i}v_i\). Outside probability
\(O(2^{-k})\), one has \(|\alpha+\gamma V|\ge 2^{-k}\).
Indeed \(V\) is uniform on a dyadic grid, and if
\(|\gamma|<1/2\) the absolute value exceeds \(1/2\). The coefficient
of \(u_i\) is
\[
 \tfrac12\rho^i\left(\alpha+\gamma\left[
 \sum_{j<i}2^{-j}v_j+2^{-i}\sum_{j>i}\rho^{j-i}v_j\right]\right).
\]
The bracket differs from \(V\) by at most \(4\cdot2^{-i}\).
Leave free just the \(k\) positions \(i=2k+10+2s\),
\(0\le s<k\), conditioning on all remaining bits. For sufficiently
large \(k\) these lie inside the word. Their coefficients have
magnitudes within one percent of
\(\rho^i|\alpha+\gamma V|/2\). Since \(\rho^2=4/9\), the entire
later tail is at most \(1.01(4/5)\) times the ideal leading magnitude.
The first differing bit thus separates two sums by
\(\gg 2^{-k}\rho^{4k}\). This exceeds twice the tolerance for
large \(k\) because \(18\rho^{12}<1\).
Only one of the \(2^k\) assignments can work. Adding the exceptional
probabilities proves the claim. Small lengths are absorbed into the
constant.

This estimate permits any fixed finite menu of such substitutions.
It does not bound the number of attainable individual heights without
a simultaneous gain condition. Even a smaller word family could
outgrow \(3^n\). The exact successor and the Chan–Pak coverage
question remain open for broader constructions.
