# Uniformly weighted dimer universality: an encoding bound and a lower bound

Euler's Boolean-face construction shows that every finite
bipartite dimer support can occur. Equal weights do **not**
require balancing arbitrary unequal-length zero runs afterwards.
A four-bit gadget consumes exactly two zeros per source type:
\[
 \text{right ALLOW}=1010,\quad
 \text{right DENY}=1001,\qquad
 \text{left baseline}=1010.
\]
Each block is followed by a 1 at the start of the next right
block (or the right tail). Use an all-one right tail and
all-zero left tail. For left type \(i\), toggle the last bit
of its baseline block \(i\) from 0 to 1. Both right choices
accept the baseline. The toggled bit is free in ALLOW and
forced to zero in DENY. Thus \(m\) such blocks program all
neighborhoods on \(m\) labeled left types with exactly \(2m\)
zeros before the terminal position, and all nonzero dimer
weights are \(2^{-(2m+1)}\). For the full bank of \(2^m\)
neighborhoods the right words are already distinct. If a
smaller specified graph uses repeated neighborhoods, append
ordinary copies of these blocks for binary right labels;
no left word toggles in the label blocks, so both labels
remain compatible and the zero count increases equally.

This is the shortest fixed-width *single-toggle* gadget
with equal numbers of zeros, when every block begins in 1
and the next right bit after the block is 1.
Widths below three have no equal-zero distinct words
beginning in 1. At width three the only distinct pair
with equal zeros is \(101,110\), which makes contradictory
requirements on the first left bit. Width four gives the
pair above. This is block optimality, not a global optimality
claim for arbitrary, interwoven encodings.

There is also a global lower bound independent of block
structure. Suppose \(m\ge3\) left words are shattered by
the compatible faces of right words (one right neighborhood
for every subset). For each \(i\), take the right word
accepting every left word except word \(i\). Since its
compatibility is a Boolean face, it must fix some coordinate
where all other \(m-1\) words agree and word \(i\) has the
opposite value. These private coordinates are distinct for
the \(m\) words when \(m\ge3\), and none is the last position,
which cannot be fixed by a right word. The right word
accepting all left words must leave every one of those
coordinates free. Its first \(w-1\) bits therefore contain
at least \(m\) zeros. If all present edges are to be weighted
equally, their common rate is at most \(2^{-m-1}\).
Thus exact uniform-weight universality has an exponential
encoding cost; the present bounds on the zero count for
the full Boolean bank are \(m\) and \(2m\).
