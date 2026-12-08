# Prime roles in tournaments: exact heights, orbit factors, and circular families

Write \(H(T)\) for the number of directed Hamiltonian paths and \(A(T)\) for the automorphism group. The fixed-spine tiling class has \(H(T)/|A(T)|\) presentations: relabeling a chosen spanning path to the fixed spine identifies two choices exactly when an automorphism takes one to the other. The action is free because a path orders all vertices. Therefore the intrinsic pair to ledger at a prime \(p\) is
\[
\big(v_p(|A(T)|),\ v_p(H(T)/|A(T)|)\big).
\]
The first entry is symmetry multiplicity, the second counts the residual prime power in the tiling class. Neither is the same as attaining \(H=p\).

## Path-total families

- **Parity:** 2 appears in neither multiplicity, since Rédei makes \(H\) odd.
- **Shared atom:** \(C_3\) has \(H=|A|=3\). Of all primes, only 3 can appear as a prime total with nontrivial automorphisms.
- **Rigid atom:** every tournament with \(H=p\ge5\) has trivial automorphism group. Prime counts nevertheless can be highly composite as counts of *other* objects associated with the board.
- **Divisor, not atom:** 7 is the known odd prime excluded as an exact height. It occurs as both a symmetry divisor and a divisor with no symmetry. The full assertion that there are no further odd prime gaps is a part, not the whole, of [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). See [the odd-ring proof of the exclusions](tournament_matrix_odd_moore_ring_7_21_20261208.md) and [the exact \(p,7p\) reduction](first25_prime_bank_chanpak_harmonics_mersenne2047_20261208.md).

Proof of rigidity. If \(|A|\ne1\) and \(H=p\), the free action forces \(|A|=p\). A nontrivial vertex orbit of that automorphism group is a \(p\)-vertex circulant tournament, hence regular. More generally, regular tournaments on any odd \(n\ge5\) have at least \(n(n-1)/2\) Hamiltonian paths. Delete one vertex. If the remainder were not strong, partition it into nonempty \(X\to Y\) along the condensation order. Averaging original outdegrees over \(X\) gives \(|Y|+(|X|-1)/2\le(n-1)/2\), hence \(|Y|\le1\); averaging original indegrees over \(Y\) yields \(|X|\le1\), impossible. [Camion's theorem](https://www.numdam.org/item/M2AN_1972__6_1_27_0/) now extends every first arc \(v\to w\) to a spanning path, by opening a Hamiltonian cycle in \(T-v\) at \(w\). Paths of an induced subtournament inject into paths of the whole tournament: insert one new vertex at a time using a deterministic legal slot, always available, and recover the old path by deletion. Thus \(H(T)\ge p(p-1)/2>p\), contradiction.

This proof gives a selector budget with a constant multiplier: if \(H=cp\) and the tournament retains an order-\(p\) vertex symmetry with \(p\ge5\), then \(p\le 2c+1\). In particular any route toward \(7p\) preserving order-\(p\) symmetry fails for \(p\ge17\). The small regular circulant census strengthens this to every prime \(p\ge7\): on 7 vertices the two possibilities are 175 and 189, on 11 the minimum is 92411, and on 13 it is 3669497. Each census uses skew sets modulo \(p\) (there are \(2^{(p-1)/2}\)), not arbitrary tournaments. If \(H=7p\) for a prime \(p\ge7\), the automorphism order can thus only be 1 or 7; it can only be 1 when \(7p<175\), and also when \(p=7\).

Here is a concrete \(7p\) example with a **real** 7-symmetry and without a \(p\)-symmetry: \(H=4151=7\cdot593\), ten vertices with outgoing bitmasks
\[
(142,156,184,240,225,195,135,512,255,383).
\]
Vertices 0 through 6 are the circular interval tournament (differences 1,2,3); they are precisely the degree-four vertices. The remaining three have degrees 1,8,8 and must be individually fixed (swapping the two degree-eight vertices would reverse their arc). Translation of the seven-vertex block is the full group, so \(H/|A|=593\). The block and the three fixed vertices are strongly connected. This rediscovers an [earlier orbit prime from the marked archive](chanpak_waves_20261113/scripts/w60_receipts.txt) via a census with an order-minimal guarantee. An order-seven automorphism on at most ten vertices has one moving orbit and at most three fixed vertices. Enumerate the two skew templates for the orbit and the \(2^{\binom{k+1}{2}}\) labeled orientations of the quotient (a collapsed moving orbit and \(k\) singletons). For \(k=0,1,2\) none of the resulting \(H/7\) is prime; for \(k=3\) precisely 593 and 827 occur. This is an order bound, not a global minimal-height bound.

## Every odd prime also occurs with no symmetry at all

This is stronger than the usual circulant construction. Let \(a\ge4\). Take a transitive spine and an apex with contacts \(O^aI^2O^aI\), where \(O\) means the apex beats that vertex, \(I\) means it loses. The whole board is strong (the apex closes the spine). A spanning path visits two increasing spine lists on either side of the apex. For the first vertex on its right at index \(j\) (an \(O\)) and last on its left at \(i>j\) (an \(I\)), the other intermediate vertices can be assigned freely, giving \(2^{i-j-1}\). The three contributing pairs of runs together give \((2^a-1)(2^{a+2}+4)\). The only other paths are the two with the apex at an end and the one with a consecutive \(I,O\) cut in the spine. Hence \(H=2^{2a+2}-1\). The construction extends the [earlier Mersenne witnesses](polygon_mersenne_apex_gewirtz_20261201/README.md) with a rigidity check on this even-exponent rail. Every spine score has multiplicity at most two, because the scores are \(m-i+[w_i=I]\), \(i=1,\ldots,m=2a+3\). The apex degree is \(2a=m-3\), and it could only create a triple if positions 3,4 were \(O,I\), whereas both are \(O\). An automorphism acts inside the score classes; at most two vertices per class forces each to be fixed, since a swap reverses their arc. Given any odd modulus \(M\), choose \(2a+2\) to be a sufficiently large even multiple of \(\operatorname{ord}_M(2)\). Thus even arbitrary prescribed prime powers can divide a **strong rigid** path count. At the small edge of the rail the word \(OOIIOOI\) similarly yields rigid \(H=63\), as positions 3,4 are \(I,I\). This separates structural divisibility from exact-height selection for every prime, not just for 7.

## Exact families at prime vertex order

Factor \(p-1=2^s m\), \(m\) odd. Every vertex-transitive tournament of prime order admits a translation \(p\)-cycle and hence a difference set \(S\) with one choice from every pair \(\{x,-x\}\). [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200) gives a normal translation subgroup (the alternative, double transitivity, contradicts arc orientation; a solvable transitive group of prime degree has a regular minimal normal subgroup of order \(p\)). The full group is \(C_p\rtimes C_d\), with \(C_d\) the multiplier stabilizer. See [Akin's rotational-tournament work](https://arxiv.org/abs/1806.11241) and the earlier [Fermat–Wieferich archive](../../01-canon/theorems/THM-4644-fermat-primes-rigid-circulant-tournaments-wieferich-orbit-explosion.md) for the starting dictionary.

- Precisely the odd divisors \(d\mid m\) can occur. In the multiplicative cyclic quotient by \(C_d\), take a consecutive half of the cosets: each negative pair receives precisely one choice, and a proper contiguous half has no rotational period, yielding exact stabilizer \(d\).
- The number of **isomorphism classes with this exact symmetry order** is
\[
N_p(d)=\frac{d}{p-1}
       \sum_{d\mid e\mid m}\mu(e/d)\,2^{(p-1)/(2e)} .
\]
Indeed the number of skew sets fixed by \(C_e\) is \(2^{(p-1)/(2e)}\) by pairing cosets; Möbius inversion gives exact stabilizer counts. An isomorphism between circulants conjugates their normal translation subgroups, so equivalence is precisely by affine transformations. Translations themselves fix the connection set, leaving multiplier orbits of length \((p-1)/d\). In particular the strongest tier \(d=m\) has \(2^{2^{s-1}-s}\) isomorphism classes.
- **Paley tier \(s=1\):** one strongest vertex-transitive class, the Paley tournament. For 7 its full group has order 21 but it has 189 paths. The regular interval board instead has 175 paths. Neither realizes 7 or 21.
- **Split tiers \(s\ge2\):** the square relation is undirected. Maximum multiplier symmetry is obtained instead by skew choices in the \(2^s\)-cycle of cosets; \(s=2,3,4,5\) yield 1,2,16,2048 strongest classes.
- **Fermat tier \(m=1\):** all vertex-transitive tournaments have translations only (not trivial automorphism group), while realizing \(H=p\) has separate witnesses \(H=2^k+1\) by the wrap arc. A prime being Fermat is an exact statement about the family of symmetries, not about whether a prime height is possible at all.
- **Wieferich refinement:** the lift to \(p^2\) differentiates ordinary and Wieferich primes by the order of 2; use the archived theorem above, not exact-height inference.

On the strongest tier, a multiplier \(g\) with \(h=v_2(\operatorname{ord}_p(g))\) either preserves the board (\(h=0\)), reverses it in one step (\(h=1\)), or changes the marked orientation through \(2^h\) boards, with the converse exactly halfway (\(h\ge2\)). This is because the stabilizer is the odd part of the multiplier group and the converse coset is \(-C_m\). These boards are isomorphic under unmarked relabeling: the phase here is an address, not an isomorphism invariant.

On the [recent fork of prime clocks](three_prime_clocks_23_89_3851_pythagorean_fold_20261208.md), 23 and 3851 have one maximal class, 89 has two. Their largest multiplier orders are 11, 1925, and 11 respectively (in order 23,3851,89). Doubling preserves strongest boards at 23 and 89 and takes them to the converse at 3851; tripling preserves at 23 and 3851 and takes eight marked steps at 89, with the converse after four. The same primes realized as exact path totals have no automorphisms at all.

## Finite path-birth families

Fix a spanning spine and enumerate its \(2^{\binom{n-1}2}\) free chords, for each \(n\le7\). Count by the last-vertex subset recurrence. First prime heights are:

- Order 3: 3.
- Order 4: 5.
- Order 5: 11, 13.
- Order 6: 17, 19, 23, 29, 31, 37, 41, 43.
- Order 7: 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 109, 113, 127, 131, 137, 139, 151, 157.

All first 25 primes except 2 and 7 appear by order seven. With the \(7p\) lens and the same board-order budget, only \(p=5,7,11,13,19\) appear, all first at order seven, without a 7-rotation. This is why a useful target passport should record two different birth orders, for \(p\) and \(7p\), together with the symmetry and the phase tier. None of these results supplies all the missing absolute heights.

Replay: for each orientation set \(d(\{v\},v)=1\) and add \(d(U,v)\) to \(d(U\cup\{w\},w)\) whenever \(w\notin U\) and the outgoing mask of \(v\) contains \(w\). Sum over final vertices. This can independently check the 4151 witness and both finite enumerations.
