# A new tail escapes the mod-3 lock without sacrificing exact repair selection

The [old gap proof](height-gaps.md) rules out using the \((432,4293)\) library for prime heights. Keep its prefix and four physical apex reversals, but choose a different tail. The new tail realizes **both nonzero residues modulo 3 at every positive depth and at every certified response**, before and after the same four flips on each chosen contact row. Absolute coverage still fails for this fixed bank.

## Construction and retreat

Twelve seven-vertex classes have \((q_1,q_2,q_3)=(89,1240,8595)\). Adjoin a source or sink to each. These ordered joins give 24 distinct eight-vertex blocks with \((89,2480,25785)\); the original blocks have neither a source nor a sink. An ordered join \(A\to B\) multiplies the cover counts \(q_r\), and its endpoint digit vector is
\[
D_{A\to B}=(q_2(B)D_A,\ q_3(A)D_B).
\]
Indeed, for a marked endpoint in \(A\) only two other pieces are available in \(B\); for one in \(B\), all three pieces remain available in \(A\). The explicit masks and independent local path-cover enumeration are in [radix-5157.mjs](radix-5157.mjs).

Divide each cover weight by the common factor 5, putting \(u=496\), \(w=5157\). A local digit is \(d=D\cdot(x-y)\), with \(x,y\) the two literal apex contact rows. The actual signed difference of four-flip gains is \(-24\cdot5^{k-1}R\), where
\[
R=\sum_{j=1}^k d_j w^{j-1}u^{k-j}.
\]
Every integer in \([-4729,4729]\) is a terminal digit. Among digits with \(|d|\le44439\), each residue mod 5157 has at least 89 actual paired contact choices and 88 distinct first rows, including at least 32 first rows with a partner sharing at least three bits. These are exact finite counts over \(24\cdot256^2\) pairs.

Start with \(|R|\le4729u^{k-1}\). Choose \(d\) such that \(du^{k-1}\equiv R\pmod w\), recurse on \((R-du^{k-1})/w\), and use a direct terminal digit at depth one. The inequality \(u(4729+44439)\le4729w\) keeps every recursive residual inside the next interval.

## Both nonzero mod-3 rails are automatic

Use the two nine-entry tables from the old gap proof. The prefix uses mask 130 before the flips and 9 afterwards; the apex loses to both anchors. There are only 72 distinct pairs of local tables modulo 3 across all new block/contact rows. Each of the two prefix states enters one of exactly three pairs of states after the first block. **From then on, every one of the 72 local transitions interchanges the same two states in its pair**, with readout 1 in one state and 2 in its partner. The two prefixes enter on opposite sides. This is a closed finite-state proof for arbitrary depth, not a check of a bounded sample of words. The replay tests all states against all 72 local transitions.

Thus every first or second contact row admitted by the exact decoder gives \(H\equiv1\pmod3\) before and \(2\pmod3\) after at odd depth, and the reverse at even depth. In particular the claim does not require the zero response or a constant digit word. The two endpoints both retain the desired signed response certificate.

## Pooled gaps remain

The 6,144 local block/contact rows give 5,990 distinct exact transfer table pairs, with just one common pair for all-win rows. Both old prefixes have an allowed outgoing contact, so the last-loss lower bound applies unchanged: a last loss in position \(j\) followed by \(s\) all-win blocks forces at least \(25785^{j-1}2480^s\) paths. The same geometric-series proof gives
\[
\#\{H\le X\}=O(X^{\log(5990)/\log(25785)})=O(X^{0.856294\ldots}),
\]
pooling every depth, all repairs, and both prefix masks. Every sufficiently large dyadic interval still contains an empty interval of length \(\Omega(X^{0.143706\ldots})\). The exponent is a lower bound on the size of a hole, not a bound on the largest hole from above.

For example, at depth one and \(R=1\), including both prefix masks, there are 32 heights from 285,136,975 to 537,325,037, with minimum gap 567,280 and maximum gap 39,592,946. The new radix repairs the congruence obstruction, not the scarcity of absolute heights.

A viable next target is a mixed-radix bank rich enough to overcome **three-piece** growth while still guaranteeing backward legality. With a common backward numerator weight \(u\) and varying denominator weights \(w_i\), the exact test is that every target residue has some legal pair \((i,d)\) with \(d\equiv Ru^{-(k-1)}\pmod{w_i}\) and \(|d|\le L(w_i/u-1)\). Blindly varying mutually coprime \(w_i\) is not enough: if each misses a residue, CRT gives a simultaneous miss. Shared residue rails or multiple block families at one denominator are the more promising choices.
