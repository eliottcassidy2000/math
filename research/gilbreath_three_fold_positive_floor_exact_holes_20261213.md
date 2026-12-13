# A positive output floor delays the disappearance of span holes

For an ordinary cap, the [two-fold holes](https://github.com/eliottcassidy2000/abstract-structures/commit/7bf1ae726d5f5ac3febde533d57ea06fc2d007c2) [vanish with three folds](https://github.com/eliottcassidy2000/math/commit/4155d4044573db30fe85f1f959c2658a95c71b49). For a genuinely positive output floor, they can instead persist as isolated lengths through three folds. This identifies the exact small-fold transition missing from the [four-or-more fold band theorem](https://github.com/eliottcassidy2000/math/commit/99792331d7b9fbddb4497e479df22f27bc7a71e3).

Fix a real interval with length L, and require exact output image [K,H], 0<K<H, with respective oriented endpoint heights A,B. Put W=H−K, U=H−A, V=H−B. Allow nonnegative drivers.

* **Two folds:** feasible iff max(U,V)=W and L=U+V.
* **Three folds:** if max(U,V)=W, the feasible interval is [U+V,2W+U+V]. Otherwise the feasible set is exactly the three candidates \(2W+U+V,\,2W+U-V,\,2W-U+V\), discarding duplicates.
* **Four folds:** for comparison the feasible interval is [2W−|A−B|,6W+U+V], by the previous band theorem.

For integer data in the two- and three-fold statements add precisely L≡A+B mod 2. For instance exact image [2,5] with both endpoint marks 4 admits only **6 and 8** at three folds, versus every real length in [6,20] at four folds (the even lattice for integer data).

## Proof

First classify **two folds with exact full image [0,W]** and endpoints u,v. If the first fold is monotone on the input, a final fold whose range contains zero and W must attain W at one endpoint and have length u+v (the monotone, endpoint-zero case is included). If the first fold turns, its image is [0,M]. The second center d lies in [0,M] to hit zero, and max(d,M−d)=W. Its two pre-final endpoint values are d±u and d±v; the input length is their sum because they are the two arms of the first fold.
- If M−d=W, at least one endpoint is on the high side with output W. Say u=W, so u's prevalue is d+W. The other prevalue is d±v; as d runs from 0 to W, the plus branch gives [W+v,3W+v]. The minus branch needs d≥v and adds nothing outside that interval.
- If d=W, the lengths are 2W±u±v, and M≥W forbids two minus signs unless at least one of u,v is zero. In that degeneracy the two-minus length is already one of the mixed-sign lengths. If either mark equals W, the allowed candidates all belong to the continuous interval just found. Otherwise the three remaining sign choices each work.

Now let the image have positive floor. If a fold attains zero at all, its last such occurrence is followed only by isometries of the current interval: a true turn of a later fold would create zero again. A single remaining fold must reflect [0,W] onto [K,H], hence its center is H, and the premarks are U,V. With three folds and last zero at tick two, the preceding classification gives exactly the advertised set. With last zero at tick one, the two following isometries can preserve or reverse orientation. Reflection gives a length already in the set. Translation requires one final endpoint equal H (since the first range [0,W] hits W at an endpoint), so U=0 or V=0; the length 2W−U−V in this case equals one of the mixed-sign candidates. If no fold hits zero, the entire map is an isometry and endpoints must be K,H in one order; its length W is already included. The same reasoning with two folds leaves just the one-fold [0,W] prerequisite, proving the first line. All constructive centers are integral when the forced parity holds: the only interval parameter requiring division is d=(L−W−v)/2 in the first branch.

**Finite check.** On inputs [0,L], 0≤L≤25, enumerate three integer drivers in [0,32], propagating endpoint marks and the exact interval image at each step. Compare against the formula for every pair A,B with 1≤K<H≤6. All 4,940 cases agree (555 attained triples of range/marks/length in this table). The unrestricted proof is analytic. A driver clock synthesized this way is not an occurrence claim about prime diagonals.
