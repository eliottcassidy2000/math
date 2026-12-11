# Growing Rule 30 word banks still have Poisson dimers, with a two-sided type structure

Extend [Hadamard's fixed-bank dimer law](hadamard_rule30_arbitrary_time_word_bank_poisson_dimers_20261211.md)
using Euler's uniform all-lag bound from the seminar.
Let \(K=K(w)\) distinct time targets of length \(w\) be arbitrary,
set \(p=2^{-w}\), and suppose the **total** intensity
\(\Lambda=nKp\) stays bounded. For the same monomer/dimer
model with exact lag-two conditional probabilities \(p_{ik}\),
the total variation error is
\[
 O\bigl(\Lambda(K/w+wKp)+Kp\bigr).
\]
In particular a bank of \(o(w)\) target words is allowed,
without periodicity or regularity in how the bank changes.
The \(K/w\) is an upper bound, not a claimed optimal threshold.

Indeed the indicator that an endpoint is occupied is the
disjoint sum of its \(K\) typed indicators. For even
non-dimer lags, summing Euler's uniform conditional overlap
over all words at both endpoints gives
\[
 nK^2p\sum_{j\ge2}C2^{-j}\exp(-c w2^{-j})
       =O(\Lambda K/w);
\]
at the very longest lags use the fresh-pivot bound as usual.
All product means and odd-lag joint terms contribute
\(O(\Lambda wKp)\). An occupied cluster of length at least
three gives a lag-four pair, of total expected number
\(O(\Lambda K e^{-cw})\). Anchor reports cannot occur two
sites apart, so the other overlap costs are unchanged when
summing their labels. The local-dependence point-process
Poisson estimate now gives the displayed bound. Replacing
the exact anchor intensities by the stated monomer/dimer
ones costs only the triple bound; endpoints cost \(O(Kp)\).

**What a surviving dimer can join.** For a right target \(v\)
write \(Z=\{t<w:v(t)=0\}\), \(z=|Z\cap[0,w-2]|\).
Its allowed left targets \(u\) form an explicit Boolean face:
their 1-positions consist of the required subset
\[
 \{t<w-1:t\notin Z,\ t+1\in Z\}
\]
plus an arbitrary subset of
\((Z\cap[0,w-2])\cup\{w-1\}\); all remaining bits are zero.
This is just the deterministic OR gate in the lag-two test.
There are exactly \(2^{z+1}\) such left targets in the full
word space, all with conditional probability \(2^{-z-1}\).
In particular any such left target has at most \(2z+2\) ones.

For \(\gamma=\lceil2\log_2(w+2)\rceil\), ignoring all dimers with
\(z>\gamma\) costs total intensity at most
\(\Lambda K2^{-\gamma-1}\), hence \(o(1)\) for the growing
banks above. Every remaining dimer then goes from a word
with \(O(\log w)\) ones on the left to one with \(O(\log w)\)
zeros on the right. The type graph of nonvanishing dimers
is therefore directed bipartite between disjoint sparse
and dense banks, even when no particular word is held
fixed across depths. One may either retain the full tiny
entries for exact finite intensities or discard them to
display this limiting structure.
