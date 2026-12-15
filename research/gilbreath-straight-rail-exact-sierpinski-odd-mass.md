# A straight Gilbreath rail has a sharp subquadratic odd-mass bound

The [turned-route hostile control](https://github.com/eliottcassidy2000/math/blob/300d286858002b8a85c0b579925f29574dd5fecf/research/gilbreath-one-parity-switch-quadratic-mass-hostile-control.md) shows that a marked larger-parent path with few odd tolls can have quadratic odd mass around it. Straight sibling rails have a different behavior. Here is the exact single-toll footprint, and the part of the arithmetic height budget it can certify.

Work in integer absolute differences reduced mod 2. Write \(D=1+S\), where \(S\) shifts on the raw row. Consider \(R\) consecutive rungs of a straight larger-parent path, say the left edge of its window (the other case is its mirror). If \(b_t\) is the parity of its sibling at rung \(t\), \(0\le t<R\), those sibling cells are the left boundary of the length-\(R\) triangle rooted one slot to the right of the rail. In that sibling triangle cell \((t,i)\) is
\[
\sum_{j\subseteq i} b_{t+j}\quad\text{in }\mathbf F_2,\qquad 0\le t,\quad 0\le i,\quad t+i<R.
\]
Here \(\subseteq\) is binary submask, and not an interval test. This follows from \(S^i=(1+D)^i\) in characteristic two.

For a single active sibling \(b_k=1\), the exact number of odd cells is
\[
W_R(k)=\#\{(j,u):0\le j\le k,\ 0\le u\le R-1-k,\ j\mathbin{\&}u=0\}.
\]
Indeed \(j=k-t\) has to be a submask of \(i\); writing \(i=j+u\) now makes the triangle constraint exactly the upper bound on \(u\). With multiple active sibling tolls one takes the XOR of these named footprints, not the sum of their supports. Their sum is an upper bound on the odd-cell count.

For \(R=2^m\) there are only \(3^m\) possible disjoint pairs, so \(s\) odd siblings give at most \(s3^m\) odd cells (intersect with the triangular area bound if useful). A single sibling at \(k=2^{m-1}-1\) already gives \(3^{m-1}+2^{m-1}\) for \(m\ge1\): the high bit of \(u\) is either zero, leaving arbitrary disjoint lower pairs, or one, forcing its remaining bits all zero. Thus \(\log_2 3\) is sharp even with just one odd sibling. For a nondyadic length, embed its marked word in the next dyadic length with padded zero sibling bits; the original footprint is unchanged in its own triangle.

## Height consequence on this exact geometric sector

If a straight larger-parent path starts from integer height \(H\) and reaches height \(h\), its integer sibling tolls telescope to \(H-h\), so \(s\le H-h\). At width \(R\) a separately verified rank bound of \(cR^2\) odd cells **inside this particular sibling triangle** therefore forces \(H-h\gg_c R^{2-\log_2 3}\). A logarithmic or polylogarithmic bound on the source gap at the relevant prime scale would contradict that requirement when \(R\) is polynomially large in the prime scale. The argument works on a long straight run of a bent route as well, but then the rank witness must be moved into that run's sibling triangle; it cannot be borrowed from a larger collar without proving containment. That is the missing step for the actual prime wall. Neither the hostile example nor the theorem assumes independent prime-gap parities.

The mechanism is a concrete [Zeckendorf-style sparse boundary read](https://github.com/eliottcassidy2000/abstract-structures/blob/c1d4b28dced31cea8a51be07c700bb7bda6905e2/abstract-concepts/gilbreath-balanced-theta-dyadic-parallel-repair.md) using Sierpiński support: when the rail turns, the next chart's coordinate read changes, so low toll count need not force a sparse full collar.
