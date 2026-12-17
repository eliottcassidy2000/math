# Exact prime-residue fence for a two-gap first contact

The [first-contact identity](https://github.com/eliottcassidy2000/math/blob/384bac3ae617c00630a5556f3d373090ecfb2106/research/gilbreath-two-long-gaps-first-contact-aperiodic-pascal-syndrome.md) and the [constant-tail primorial fence](https://github.com/eliottcassidy2000/math/blob/94ebe003f2e4bb66d31c7d7f1fcb20782eae7717/research/gilbreath-parity-tail-primorial-fence-with-height-edits.md) ask different questions. Here we keep two alternating **raw** even prime gaps, and then impose zero first contact on the two outside gaps. The exact sieve survives that coupling.

## Two-strand run cutoff

Let a,b be positive even gaps, S=a+b, and k the number of gaps beginning with a. The prime offsets are jS for 0≤j≤floor(k/2), and a+jS for 0≤j≤floor((k−1)/2). For an odd prime q dividing S these occupy at most two residues, so cannot veto. Otherwise multiply by S⁻¹ mod q and set r to the least nonnegative residue of aS⁻¹. For k=2m the two arcs of offset residues are [0,m] and [r,r+m−1] modulo q; for k=2m+1 they are [0,m] and [r,r+m]. For 1≤r≤q−1 the even case first covers at m=max(r−1,q−r), the odd case at m=max(r−1,q−1−r): no gap can remain immediately before r or beyond the second arc. Wrapped portions of the second arc cannot fill the former gap if r>m+1. Taking the smaller of those two k gives the first veto. For r=0 the veto is k=2q−2. Test only q≤k+1, and note q=2 never vetoes. The long-run primorial fence follows already from the first strand: every odd prime q≤floor(k/2)+1 must divide S if every endpoint exceeds those primes. In particular k≤(2+o(1)) log S as S grows in such families, by the prime number theorem. Modulo 5 a late run starting with a=2,b=4 cannot have five gaps, whereas a=4,b=2 cannot have six. These are phase-specific vetoes, not a uniform bound for varying gap sizes.

## Two outside gaps

The alternating collar g has constant first difference |a−b|, then zero, so its left-minus-right edge sum Δ equals first minus last raw gap (zero at odd k). Write D=sum(g). If the two outside gaps A,B dominate their respective edge sums, first contact is |A−B−Δ|. For any specified signed contact select B=A+c, with fixed even c (zero contact takes c=−Δ). The inside offsets E are fixed and the new offsets are −A and D+A+c. At prime q, put F={x mod q : x+e≠0 for all e in E}, and h=−D−c. The new offsets forbid just x=A and x=h−A. It follows exactly:

- F empty: every A fails.
- F={f}: only A=f or A=h−f fails, possibly the same class.
- F={f,g}: only A=f or g can fail, and they fail iff f+g=h.
- |F|≥3: all A survive.

This criterion applies to any fixed inner collar, not just an alternating one. Odd q>k+3 cannot veto. With even A the local counts at the relevant odd primes multiply by CRT, yielding the exact density **of admissible shoulder sizes**, not a density of prime occurrences.

## An actual consecutive-prime fixture

Take g=(2,4,2,4), D=12, Δ=−2. Then zero contact takes B=A+2 and the edge sums are 4 and 6. The exact veto classes for even A≥4 are 2 mod 3, 0 or 1 mod 5, and 3 or 4 mod 7. The remaining fraction is (2/3)(3/5)(5/7)=2/7. This is not just an admissible pattern: the consecutive primes
`201809, 201821, 201823, 201827, 201829, 201833, 201847`
have gaps (12,2,4,2,4,14). Their rows are (10,2,2,2,10), (8,0,0,8), (8,0,8), (8,8), (0), so the two hot edges first meet at zero. Small exceptions are possible when an endpoint equals the blocking prime: e.g. (7,11,13,17,19,23,29) has A=4 yet its left exterior prime equals 7.

Conditional converse: for a fixed admissible A and specified contact, choose separate primes exceeding the whole span to kill every unwanted interior position by CRT. This does not hit an endpoint. The endpoint forms on the resulting progression are admissible, since at other primes the progression multiplier is a unit. Dickson's conjecture would give infinitely many consecutive-prime instances for that fixed A. No such converse is used for the finite fixture, and there is no claim about the anchored prime-2 wall.

## Replays and source transfer

- Exhaustive residue check of the two-strand formulas covered all 1,058 pairs (q,r) for odd q≤97. To reproduce, add floor(i/2)+(i mod 2)r modulo q until the set has q points and compare the first i with the formula. 
- For the fixture, trial divide every integer in [201809,201847] by all integers from 2 through its square root, retaining precisely the displayed seven values.
- The [prime-residue OR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) suggested retaining the actual prime residues before passing to a Pascal observable. The [odd-lane decimation card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pulse-odd-lane-decimation.md) suggested splitting a literal two-step clock into two progressions, not transferring its dominance assumptions.
- Three archive draws: [March fractional simplex coefficients](https://github.com/eliottcassidy2000/math/commit/8391737ca96e0211ef6cb74f803c3c4e3f252ce6) use the paired-index and prefix-sum distinction, but no coefficient estimates imply a prime veto; [July unit-residue lemma](https://github.com/eliottcassidy2000/math/commit/8ba4b951e81ddebf0569e4aa8314c4673943af52) made a missing residue a constructive mark rather than a mere count, also the distinction between F and |F| here; [December two-step Cayley Farey cells](https://github.com/eliottcassidy2000/math/commit/5dabe5d64cdecd36d4ccd1c89624bf40daee1caf) make the inverse step a chart coordinate, which here straightens the two strands. No graph Hamiltonicity statement is used.
