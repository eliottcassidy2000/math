# The carousel is forced by universal weighted score matching

[Hadamard's odd-carousel Laplacian collision](https://github.com/eliottcassidy2000/math/commit/ba3ef8650f58c02dda75e04ad43d6132aeec029e) uses an exact weighted-score permutation. That mechanism characterizes the carousel among **all** tournament quotients, not just among circulants.

For a tournament \(T\) on \(n\) vertices, assign positive child weights \(w_j\). Let \(d_i(w)=\sum_{i\to j}w_j\) and \(e_i(w)=\sum_{j\to i}w_j\). Then the weighted outgoing and incoming score multisets agree for every \(w\) if and only if \(T\) is the odd carousel (including the one-vertex case). It is enough to check the single superincreasing weight assignment \(w_j=2^j\), since those sums identify the underlying neighbor sets.

Indeed, universal agreement of multisets gives equality of the products of the monic linear factors \(t-d_i(w)\) and \(t-e_i(w)\), as polynomials in \(t,w\). Factor matching yields a permutation \(\pi\) such that the outgoing neighbor set of \(\pi(i)\) is exactly the incoming neighbor set of \(i\). With the \(0/1\) adjacency entries \(A_{ij}\) this means
\[
 A_{\pi(i),j}=A_{j,i}=
 \begin{cases}1-A_{ij},&i\ne j,\\0,&i=j.\end{cases}
\]

Fix a column \(j\). Along a \(\pi\)-cycle avoiding \(j\), this bit must alternate, so that cycle is even. Along the cycle containing \(j\), the first \(j\)-bit and its successor are both zero; all subsequent transitions alternate, and the last bit must be one (unless the cycle is a singleton). This cycle has odd length. Since every cycle is odd when the column is chosen inside it, no disjoint cycle can exist. Thus \(\pi\) is one odd cycle (one vertex is immediate), and the same recurrence says \(j\to\pi^k(j)\) precisely for odd \(k\), \(1\le k<n\). For \(n=2m+1\) this is the usual carousel after the invertible cyclic relabeling that multiplies offsets by \(-2^{-1}\). Conversely the odd-step carousel has exactly the neighbor-set permutation just constructed.

The converse is about the **weighted score permutation**. It is not a classification of all quotients whose outgoing Laplacian polynomial happens to survive reversal, or of accidental weighted coincidences at nongeneric weights.
