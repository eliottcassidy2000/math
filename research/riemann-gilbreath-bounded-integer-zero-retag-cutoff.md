# Bounded integer tapes: a finite test for having no winner loop

[Kaczynski's binary rigidity and first-loop criterion](https://github.com/eliottcassidy2000/math/blob/566a50b4705128a5593e52324944462207505c19/research/plane-flag-first-loop-and-rule90-rigidity.md) extend to a finite horizon for any bounded integer tape. Let D be adjacent absolute difference and suppose the bi-infinite tape or cyclic tape of length at least 3 takes values in {0,…,H}. If a strict peak ever occurs, the **first** occurs by row 2H. Consequently if a winner loop ever occurs, the first occurs by row 2H+2. In the no-loop case, by row 2H the orbit is either zero or a translate of (R,R,0) repeated for some positive integer R. The initial tape need not already have that form.

## The maximum doublet argument

Suppose H>0 and rows zero through three have no strict peaks. Any entry H in D X must come from an edge between 0 and H. Three consecutive H's in D X would force alternating extremes in a length-four segment of X, hence a strict peak in X. Because row one also has no peaks, every H in row one sits in a doublet: an isolated H would itself be a strict peak.

If there is an H in row two, the same run-length argument applied to rows one and two makes it part of a doublet. That doublet arises from H,0,H in row one: 0,H,0 would be a strict peak. Each of these two H's belongs to a row-one doublet, so the full local pattern is H,H,0,H,H, and the resulting row-two H,H is flanked by zeros.

Consider the boundary between a flanking zero and its doublet in row two. It makes an H in row three. The difference inside the doublet is zero, so row three can avoid an isolated H only if the other neighboring difference is also H. The site beyond the flanking zero in row two must therefore be H. The same argument works on both sides and applies to every doublet reached. Hence row two is entirely periodic H,H,0 (up to shift), or the situation is impossible on a circle whose circumference is not divisible by three. This periodic tail has no strict peaks forever.

## Induction

For H=1 use the binary theorem (first peak by row two, otherwise row two is already zero or periodic). For H≥2, if a peak occurs in rows zero through three, its depth is at most 2H. Otherwise the maximum-doublet lemma either settles the whole tail in row two or gives row two values in {0,…,H−1}. Apply induction to that row. H=0 is the trivial constant zero. Finally translate peak depth to loop depth using the two-row lag; the conclusion concerns the fixed shared-source encoding, not descent for the prime wall.

An explicit nonbinary loop-free example is the cyclic word (1,2,2,1,0,0). Its first differences are (1,0,1,1,0,1), already period three. A separate census checked binary through four-symbol cyclic tapes at small widths, including the height-three tape (2,3,3,2,0) whose first peak is at depth four. The bound 2H is not asserted sharp beyond the binary case.
