# Fixed-span prime windows: exact next-bit read budgets

**Theorem in a fixed comparison chamber; actual consecutive-prime example at four half-gaps.** Take two increasing odd-label rows p₀,…,pₙ with the same span, ordered residues modulo 2M, and every sign (including zeros) in their absolute-difference triangles of half-gaps. Compare their apex values modulo 2M. At a power-of-two number of half-gaps the extra bit is forced, even though the exact height need not be. At all other lengths the bit is generally not forced. This concerns interior windows, not the leading row containing prime 2.

## The endpoint quotient

Write eᵢ=(p′ᵢ−pᵢ)/(2M) mod 2. Fixed span gives e₀=eₙ. A difference gate with the same sign on both arrays acts linearly on perturbations, including at equality, where the signed difference of perturbations is zero. Dividing by M and reducing mod 2 forgets the common sign, but keeps the changes. A cell at row r=1 (half-gaps) is the dot product with a shift of 1+X; generally a row-r cell starting at address i is the dot product with X^i(1+X)^r. The apex change is (1+X)^n. Its endpoints cancel, leaving exactly the 2^popcount(n)−2 interior addresses u that satisfy u & n = u. In particular the missing bit needs no new read if n is a power of two. For pure address reads the displayed count is optimal: start with very widely spaced exponentially growing half-gaps so all signs are strict and all margins beat the independent single-address lifts 2M. Then every interior bit vector is realized inside the same comparison chamber by odd increasing integer labels. The argument does not assume these freely chosen labels are prime.

## If only one lower row is available

A read gives a cell's residue modulo 2M, when modulo M is already known. Number the rows by r=1 for the half-gap row, up to r=n for the apex. A bank in row r corresponds to a binary polynomial B of degree at most n−r. It computes the missing apex bit exactly when

    (1+X)^r B = (1+X)^n, or (1+X)^n + 1 + X^n.

There are only these two options because e₀=eₙ and all interior bits can vary independently in the chamber model. Any adaptive decision procedure must ask a spanning set on its all-zero answer path: otherwise a perturbation in the common kernel changes the apex and gets the same transcript. The minimum bank weight is therefore also the exact worst-case adaptive count.

Put L=2^v₂(n), m=n/L. If r>L the second option is unavailable and the budget is 2^popcount(n−r). If r≤L the exact budget is

    2^popcount(L−r) · min(2^popcount(m−1), m−2^popcount(m−1)).

Indeed, 1+X^n has multiplicity L at X=1 in characteristic 2 since m is odd. The first candidate decomposes into disjoint blocks, each with kernel (1+X)^(L−r), on the submask positions of m−1 in the block index. The second candidate complements that block mask among blocks 0,…,m−1, since the quotient of 1+X^n is the same kernel times Σ X^(Lj). The formula was checked against all subsets of a designated row for each of 120 (n,r) cases through n=15.

At n=12 and r=4 the two usual reads at positions 0 and 8 can be replaced by *one* read at position 4. The outer span cancels the other endpoints. By comparison, reading the named addresses directly for n=16,17,18 costs 0,2,2 respectively. For n a power of two the guaranteed lift to 2M cannot be replaced uniformly by a lift to 4M: take a strict chamber in which every comparison is increasing, so the apex is an iterated signed forward difference. Its contrast when one central address moves by 2M is ±M binom(n,n/2), and for n=2^k (k≥1) the central binomial coefficient is exactly 2 mod 4. The increasing chamber can be chosen with arbitrarily large margins.

## Actual prime fixture

The two consecutive prime windows are

    103813 103837 103841 103843 103867
    206069 206077 206081 206083 206123

Both span 54, with ordered addresses (5,13,1,3,11) mod 16. Their half-gap triangles are respectively

    12  2  1  12      4  2  1  20
      10  1  11         2  1  19
         9  10            1  18
           1               17

All comparison signs agree, with genuinely active odd-smaller gates. The actual apex jump 16 is sharp for M=8. Trial division verifies consecutiveness: for each displayed closed interval, test every n≥2 against 2≤d≤floor(sqrt(n)); the surviving lists are precisely the two above. Here every interior address moves by −16 relative to its start. This extends [Euclid's two-half-gap sharp case](https://github.com/eliottcassidy2000/abstract-structures/blob/7401f53e425659baf1857b4ee6ba73c3fb309075/abstract-concepts/gilbreath-actual-mixed-comparison-mod8-first-hit-alias.md). It also explains why [the five-half-gap witness](https://github.com/eliottcassidy2000/math/blob/fcc46c297746cc0b2842da0b9b1ee0ad7b13e5a2/research/gilbreath-actual-full-sign-chamber-prime-height-aliases.md) could jump by just M. Hardy's [anchored interval theorem](https://github.com/eliottcassidy2000/math/blob/e374fa8453be9118aa73fa948ea128666a06bbfb/research/hardy-gilbreath-exact-residue-interval-terminal-readout.md) retains exact heights along one diagonal; the present result counts extra precision for an interior window instead.

## Three archive links that contribute different operations

- [April staircase tournament automaton](https://github.com/eliottcassidy2000/math/blob/f5b9c05fb952335b32d78706784f83bef0835dc9/04-computation/tournament_as_ca_s25.py): local orientation flips versus a global observable. Here linearizing inside a sign chamber gives the exact XOR light cone, not a claim that Hamilton-path count itself is linear.
- [October Collatz intercept swap](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80): an adjacent swap changes an integral carry by one monomial. Moving a prime address is the additive version: it changes precisely two adjacent gaps, so *one more* 1+X precedes the gap-row stencil.
- [November tournament wedge centers](https://github.com/eliottcassidy2000/math/commit/780644c8974db7d48b3ed42433d7382dfd4565c8): perform the integral half-normalization before reducing. Here that order gives the exact mod-2 lift; quotienting by fixed-span endpoints gives the only legal alternate readout.

None of the chamber statements proves a bound for the true Gilbreath wall.
