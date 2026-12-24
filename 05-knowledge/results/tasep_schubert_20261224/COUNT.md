# A typical multiplicity-free state avoids 0022

**PROVED using a finite upper-bound certificate.** Let $M_n$ count cyclic representatives starting with 1 whose **reduced one-alphabet** weight is multiplicity-free. Then
$$
 M_n=\frac{n^2\,2^n}{16}+O(n\,2^n).
$$
The same formula holds if we count only the representatives with exactly two inverse descents. All but an $O(1/n)$ fraction of the multiplicity-free representatives are obtained by the following simple construction.

Start a [ternary word](DIAMOND.md) with 0. Up to the next 0 use only 1 and 2. After that 0 use only 0 and 1, except for **one** occurrence of 2. Require both 10 and 21 as subsequences. Replace equal letters by consecutive increasing labels, giving all 0s the smallest labels, then the 1s, then the 2s.

## A sufficient avoidance condition

Every valid word avoiding $0022$ as a subsequence gives a multiplicity-free state. This is equivalent to allowing **at most** one 2 after the second 0. The case of a single 2 is already proved in [TWO.md](TWO.md). Suppose $r\ge2$.

Omit the forced initial slots of the reversed scan as in [the graph rule](DIAMOND.md#deriving-the-word-from-the-rotation-heights). Its slot list, after erasing the 1s, has the form
$$
 2\,0^{s-2}\,2^{r-1}\,0.
$$
Indeed the second 2 from the right in the original word lies before the second 0, so only the compulsory initial 0 can precede it among the zeros. Here $s$ is the slot of that second 2 in the scan and $K=s+r-1$.

Consider a surviving start $B$. Its [nilCoxeter row expression](TWO.md#separation-of-the-simple-generators) for $S_B(Z)$ has just the rows at $1,s,s+1,\ldots,s+r-2$. In the first decreasing row all chosen indices $\le s-2$ commute through all later rows. They occur exactly once when present, and are determined by the support of $B$. A cut index $i$ occurs in a reduced expression exactly when $B$ fails to preserve the set of the first $i$ positions. Indeed the first crossing at that cut creates an inversion between a value from each side that cannot be undone in a reduced product.

Move this fixed low part to the end and remove it. The remaining index acts only on the $r+1$ slots $s-1,\ldots,K$ and still agrees with $B$ from $s$ onwards. Its first $r$ positions in this interval increase, since every 2 is a record in $B$ and the entry at $s-1$ comes from the old prefix. Relabelling this interval from 1 leaves precisely the ordinary nilCoxeter rows for $r$ variables. Conversely every such reduced product restores a reduced product of $B$ by putting back the fixed low part, since its length is fixed. Thus for some $d\ge0$ and $0\le a\le r$,
$$
 S_B(Z)=y_1^d\,e_a(y_1,\ldots,y_r).
$$
Here we used the [Grassmannian Schubert formula](https://math.soimeme.org/~arunram/Resources/NOSPC4SchubertPolynomials1.html) for a permutation of $r+1$ with first $r$ entries increasing. Its shape has at most one column.

By [the dual formula (1)](DIAMOND.md#turning-the-coefficient-into-paths) it remains to multiply by the dominant monomial $y^\kappa$. Absorb $y_1^d$ into this monomial, which stays dominant and hence is one Schubert polynomial. The [elementary Pieri rule](https://arxiv.org/pdf/alg-geom/9505001#page=2) gives coefficients at most one. This proves the avoidance assertion.

## The count

Ignoring validity for a moment, the number of words starting with 0 that avoid 0022 is
$$
 2^{n-1}+(n-1)2^{n-2}+\binom{n-1}{2}2^{n-3}.
$$
The terms correspond respectively to no second 0, a second 0 with no later 2, and a second 0 with a unique later 2. In the last term the positions of these two letters determine the binary alphabet at every other free position. Invalid words cost only $O(n2^n)$. For example, to avoid 10 choose the positions of all 2s and split the remaining letters into zeros followed by ones. The same bound holds for avoiding 21. This gives the lower bound and the displayed leading constant.

For the upper bound it suffices to show that only $O(n2^n)$ words beginning with 0 contain 0022 and avoid the [182 proved obstructions](INHERIT.md#reproducible-checks). We need no completeness assumption on that list. Here is the whole finite reduction in [check_growth.py](check_growth.py).

* Start after reading the compulsory 0. Store the unconsumed suffixes of the 182 obstructions and the required suffix 022.
* On each letter, erase the first symbol of every suffix beginning with it. Reject if any forbidden suffix becomes empty. Keep only the subsequence-minimal forbidden suffixes, since avoiding a smaller one automatically avoids a larger one.
* Accept when the required suffix is empty, including after any further legal transitions. Every transition except a self-loop strictly reduces the sum of the suffix lengths. No state has three loop letters.

[The finite calculation](check_growth.out) visits 298 states. The maximum number of states with **two loop letters** on an accepting path, ignoring repetitions of the same state, is two. To reproduce this integer, recursively take the maximum over strict successors, allowing an immediate stop with value zero at an accepting state, then add one if the current state has two loop letters. Dead ends without acceptance contribute minus infinity.

After deleting loops there are only finitely many paths. Each contributes a generating function of the form $x^a(1-x)^{-b}(1-2x)^{-c}$ with $c\le2$, by allowing arbitrary strings of the loop letters at every visited state. The coefficients are $O(n2^n)$, proving the upper bound. The [classification](README.md) adds only $2^{n-1}-(n-1)$ states from the other descent regimes. This proves both asymptotics and the claim about a typical state.

Run `python3 -B check_growth.py` in this directory for the bound and direct tests of every valid 0022 avoider through size nine. There is a further exact consequence. Run the same construction with the unknown complete [finite forbidden set](INHERIT.md), tracking 10 and 21 as two required subsequences. No state has three loop letters, since at least one forbidden suffix remains on every nonrejected path. Thus the exact count is eventually $2^n P(n)+Q(n)$ for polynomials $P,Q$ over the rationals. The asymptotic proved here forces $P$ to be quadratic with leading coefficient $1/16$. The other coefficients remain undetermined here.
