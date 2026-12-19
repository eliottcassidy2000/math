# Shift-three first-hit chains at every threshold

Extend the [binary forced stencil](https://github.com/eliottcassidy2000/math/blob/f394097e904aa9891137f83d7c5932b7430b442f/research/erdos-gilbreath-shift-three-forced-stencil-bounded-first-hit-maxima.md). For the nonnegative absolute-difference triangle call a column cold at height ≤B, B a positive integer. If columns i and i+3 first exceed B at the same depth r, and row r−3 is in both cold histories, then the left anchor in row r−3 is strictly greater than the right anchor. Consequently at most B+1 marks spaced three apart can first hit simultaneously. That bound is sharp on nonnegative integer tapes, already at depth three. The sharp minimum top-row maximum for a depth-three chain of B+1 marks is 3B.

Proof. Write (a,b,c,d) for the four intervening entries at row r−3, P=|a−b|, Q=|b−c|, R=|c−d|. Then a,d,P,U=|P−Q| are all at most B. The left hit is |U−V|>B for V=|Q−R|, so V≥U+B+1. Reverse triangle inequality gives V≤|b−d|. If b≤d this is at most B, impossible. Thus

    U+B+1 ≤ V ≤ b−d ≤ a+P−d ≤ a+B−d.

In particular a>d and the left hit is at most B+a−d−U≤2B. Equality of the chain length B+1 forces the old marked anchors to be B,B−1,...,0. For each unit decrease the displayed inequalities are all equalities, so P=Q=B and b=a+B. The potential values of c are a and a+2B. If c=a then V=|B−1|, impossible; hence c=a+2B. This forces a top-row entry 3B when r=3, and generalizes the unique binary seam (1,2,3,0).

Attainment: concatenate triples (a,a+B,a+2B) for a=B,B−1,...,1, then append (0,0,0,B+1). The marks are at positions 0,3,...,3B. At any positive anchor a, the next anchor is a−1, and (P,Q,R)=(B,B,2B+1); the history is (a,B,0,B+1). At the zero anchor it is (0,0,0,B+1). All first hits have the same height B+1. This is an integer-tape theorem; the attaining tape includes zeros and no prime-tuple assertion is made. The bound on any tape includes actual prime-gap tapes.

## Sharp spatial density at depth three

At any fixed first-hot depth r≥3 for which rows r−1,r−2,r−3 are cold histories at the marks, gaps of one and two are impossible. For a gap of one the cold heights in row r−1 differ by at most B. For a gap of two use D²x_i≤|x_i−x_(i+2)| on row r−2, again at most B. In any ordered list of marks, a string of gaps equal to three has at most B entries by the strict-chain theorem; each run of at most B such gaps is separated by a gap of at least four. The upper spatial density is therefore (B+1)/(3B+4), independent of r. At depth three repeat the attaining word above, of period 3B+4. Its marks achieve that density (no extra positions can be hot at the same first depth in the available gaps). For B=1 this recovers the 2/7 density; the proof does not claim sharpness at every later r or on prime-gap tapes.
