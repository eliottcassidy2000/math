# Truth-table rigidity and the information Collatz needs

The [TT rigidity note](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) treats arbitrary order automorphisms of the quotient of Cantor space by mutual truth-table reducibility. Its proof first gets a countable family of potential marked outputs by independent masks, then uses generic meets and translated lists to identify the correct candidate before applying Borel rigidity. The masks and the final identification are different steps. This note uses their [total-program definition](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/RequestProject/TT/Defs.lean); it does not independently run the Lean build.

## The direct quotient map collapses every step

Let T on Z₂ be the shortcut Collatz map: x/2 on even x and (3x+1)/2 on odd x. Its output digit at depth n is computed from x mod 2^(n+1), so it is a total truth-table functional. The two inverse branches are y↦2y and y↦(2y−1)/3, both total truth-table functionals; division by 3 uses the inverse modulo each 2^n. For any fixed x one of these branches recovers x from T(x). It follows that [T(x)]_tt=[x]_tt for every x, without any rigidity theorem. The entire quotient dynamics is already the identity. This is a different obstruction from the [finite-group order-label obstruction](https://github.com/eliottcassidy2000/math/blob/2ae77141c54c59dacb46a0b810b7a31aee8d170e/research/riemann-collatz-aut-tower-polynomial-order-obstruction.md).

## The collapse loses infinitely many orbit components in every degree

The parity itinerary Q(x)=(T^j(x) mod 2) is a truth-table isomorphism of the underlying binary spaces: the first n parities depend only on x mod 2^n, and reversing the named inverse branches on any terminal 2-adic value recovers the unique initial residue mod 2^n. Each inverse branch raises the modulus of agreement by one. Thus Q is a computable homeomorphism with computable inverse and conjugates T to the left shift. Two points lie in the same weak component of the functional graph exactly when their itineraries have a common tail after possibly unequal finite shifts.

Fix any binary oracle X. For each m≥0 encode its jth bit as the block
```
0^m X(j) (1−X(j)).
```
This map and its decoder are total truth-table functionals. The resulting itinerary has limiting one-density 1/(m+2), since every full block contains exactly one 1 and the incomplete block contributes bounded error. Different m therefore never share a tail, even after different shifts. Applying Q inverse places all these different Collatz components in the **same** tt-degree [X].

Even in degree zero there are both periodic and nonpreperiodic 2-adic points: compare x=1 with the computable parity stream whose 1s are precisely at powers of two. That stream is not eventually periodic because it has infinitely many 1s and unbounded intervening zero runs. Prefixing a fixed finite parity word to both types preserves this distinction and the degree, so every 2-adic cylinder of initial values contains such degree-zero examples. This says nothing about the existence of a divergent **positive integer**. It means that passing to the degree, or reading any fixed finite prefix of the itinerary, erases the very distinction we need on the full 2-adic domain.

## Transfer to the tower question

The useful import is the paper's *marked reconstruction step*, not the bare statement of rigidity: first specify which marks recover the time-sensitive object before invoking a theorem on the quotient. The parity itinerary is an exact marked reconstruction for the 2-adic Collatz map, but the degree quotient is not. This rules out a direct TT-degree encoding of orbit components or of eventual periodicity over Z₂. It neither rules out a different enriched encoding by finite-group towers nor produces an Archimedean descent invariant for positive integers.
