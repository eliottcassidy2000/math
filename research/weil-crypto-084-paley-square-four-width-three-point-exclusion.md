# Paley-square nontransposition rank-two trade: asymptotic FOUR field widths
Session 084. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000084-merkle-public-key-near-optimal/README.md) only; independent finite-field geometry. Strengthens [the three-width conic bound](https://github.com/eliottcassidy2000/math/commit/8070a652566c7607121489bb493fcba25cfc8c34) by classifying three-point directional lines.

**Theorem.** For odd prime p≥401, every rank-two nontransposition conference trade from Paley(p²) touches
t ≥ 4p−4−8 sqrt(5p).
In particular the liminf t/p along any unbounded sequence of such trades is at least4. This is still a necessary support bound, not nonexistence of higher rank or of square-field nontransposition trades.

Use signed rectangle shores a≤b even, h positive odd after absolute value, n=p²=h²+ab, h≤a−1; a=2 gives h=1 and the known literal vertex transposition (the opposite signs at the two sites and the cross rectangle identify their entire row-difference set). Thus assume a≥4. Retain x,y the balanced signed vectors with Sx=h x−a y (if original h negative, its residue sign pair is unchanged). The mod-p polynomial P=Sx has support T exactly (a,h nonzero modp). The prior result excludes h≡±a modp, and gives t≥3p−3/2−C sqrt(p), C=sqrt(10)(3/2)^(3/2), plus the actual two-point-line incidence bound.

## 1. Ratio-two cases are impossible at large p
The only possible way three members of {±h,±a} sum to zero modp (p≥5) is that one magnitude is congruent to twice the other up to sign. First 2h−a lies strictly between −p and p so 2h≡a forces a=2h. Then h divides p² because ab=p²−h², so h=1,a=2, excluded. The alternative 2h+a≡0 is a positive even quantity less than3p, hence equals2p. Then a=2(p−h), b=(p+h)/2, t=(5p−3h)/2<2p since a<p gives h>p/2, contradicting minimum support.
For 2a≡±h, one of 2a+h=p or 2a−h=p holds (odd positive quantities less than3p). Either gives b=4(p−a), t=4p−3a, and a>p/3 from 0<h<a. Thus t<3p. The zero-centroid case has t≥3p, so the centroid is nonzero and the p active directions of 083 all have degree p−2 restrictions, at least2 touched sites per line, each line sum zero modp.

A three-point line in the ratio-two case MUST contain one U site and two V sites: two U values plus one V would need the already excluded 2h≡±a. Therefore any active direction has at most a three-point lines. Let c2(direction) count its two-point lines. Counting all p parallel lines gives t≥4p−2c2−a. On average over the p directions the two-point count is at most 3/2+C sqrt(p), by 083's circle incidence inequality since t<3p. Hence t≥4p−a−3−2C sqrt(p). Compare with t=4p−3a: a≤3/2+C sqrt(p). For p≥401 this contradicts a>p/3 (direct at401 and grows thereafter). Thus neither ratio-two relation can occur.

## 2. Four-point threshold
Since no three nonzero values of P can sum to zero modp, every line on which the polynomial has at least three nonzero positions in fact has at least four. Let δ be its exact moment degree drop from 082.

- δ≥3: generalized Reed–Muller gives support≥4p directly.
- δ=2: the leading homogeneous part is the (p−5)/2-th power of the anisotropic norm times a nonzero homogeneous quadratic form. This follows by second translation expansion of Norm^((p−1)/2), or the rectangular Frobenius moment coefficients of 082. There are at most two zero directions. On any remaining parallel family each line has exact degree p−3 and therefore at least three nonzero sites. Sum on each line zero, so at least four; t≥4p.
- δ=1: the p active directions have only two-point lines or lines of at least four positions. If t≥4p we're done. Otherwise each direction has c2≥(4p−t)/2. The two-point circle bound of 083 is still applicable, giving total c2 across p directions ≤t/2+sqrt(10)(t/2)^(3/2) ≤2p+sqrt(10)(2p)^(3/2). Consequently
p(4p−t)/2≤2p+sqrt(10)(2p)^(3/2),
which rearranges to the asserted 4p−4−8sqrt(5p).

This proves the theorem with explicit finite threshold. It recovers the user's requested 3→4 shift as a literal finite-field moment/geometry exclusion: two-site lines obey circle curvature, three-site lines force a ratio-two relation, and the rectangle identity disallows that relation at large p. Four-site lines are the new frontier; their detailed sign balance is not yet controlled.

Roots: [Pythagorean norm rectangle](https://github.com/eliottcassidy2000/math/commit/3bcbb8b8ed4765271facf301175c3b2e34a54106), [Frobenius mixed moment](https://github.com/eliottcassidy2000/math/commit/52343a4aa53f0e3acc3789718566da8300529c88), [chorded norm circle](https://github.com/eliottcassidy2000/math/commit/8070a652566c7607121489bb493fcba25cfc8c34). Peer prime-Paley rigidity uses a stronger cyclic uncertainty theorem, which does not apply directly to square fields. The present four-width theorem uses actual rectangle sign values, not only the generic spectral rank bound, and is independent of the triangle-free incidence #151 work.
