# The one-mark deck has an exact additive readout

The one-deletion deck need not identify every word within a weight class. Pairwise cancellation gives an exact readout without doing that identification. For an even affine-dependency code \(D\le\mathbb F_2^t\) and each nonzero weight \(w\), define the **color sum**
\[
s_w=\bigoplus_{\substack{u\in D\\ |u|=w}}u.
\]
Then the unmarked weight ledger and the unlabelled one-deletion deck determine the entire subcode \(S=\operatorname{span}\{s_w\}\), up to a common coordinate permutation, with its generators by weight class. In particular, if the color sums span \(D\), those decks reconstruct the whole affine error configuration. The rank condition is decidable from the decks themselves.

Indeed, let \(B_w\) be the total number of weight-\(w\) words, and let \(B_w(i)\) be the number surviving deletion of site \(i\), i.e. those with coordinate zero. The \(i\)-th bit of \(s_w\) is exactly
\[
s_w(i) = B_w-B_w(i)\pmod2.
\]
Order the unlabelled cards arbitrarily and use this formula in each column. A different card ordering makes just a common coordinate permutation. Thus this additive view is always preserved even if the original configuration is not. It does not demand a singleton weight class. A partial rank \(r<\dim D\) gives the \(r\)-dimensional linear projection of the generator columns and can be kept while extra readings resolve the remaining fibers. This is a sufficient reconstruction test, not a characterization of all reconstructible decks.

## Exact example: no singleton weight, but full recovery

In a four-dimensional parameter space, index the nonzero words by \(1,\ldots,15\) as bit-vectors. Assign weights \(32,40,48,56,64\) to the successive classes
\[
(12,13,8),\quad(5,2,10),\quad(4,15,7),\quad(14,9,1),\quad(6,3,11).
\]
The generator-column multiplicities at labels \(1,\ldots,15\) are
\[
(12,16,6,2,20,0,2,0,2,2,4,8,6,6,4),
\]
giving length 90. Directly, for each parameter word \(u\), sum the multiplicities with \(u\cdot v=1\) to obtain the assigned weight. All nonzero words are even and have weight at least four, so this is a valid affine-dependency code. There are three words at every occupied nonzero weight: no singleton labels are available. The class XORs in parameter coordinates are \(9,13,12,6,14\), which span the four-dimensional parameter space. Therefore the one-mark spectrum reconstructs the configuration anyway.

In contrast, in the all-history rank-four pair every class parity can be read, yet no additional information is created by retaining them: the one-mark decks already agree. The grouped experiment adds a genuinely different relational observable.
