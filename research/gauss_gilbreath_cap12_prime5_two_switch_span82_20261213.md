# Two prime-five-active switches at cap 12: exact span 82

Use the [single-box sharp cap](https://github.com/eliottcassidy2000/math/commit/a8730174ef803f95e8a04629418558d8b9cb26ea). At raw gap cap 12, every midpoint switch that can affect residue occupancy at 5 has the box
`b+{0,10,18 or 22,30,40}`.
The whole union of its two variants, not just a named setting, occupies {b,b+1} modulo 3 and every class but b−1 modulo 7.

Consequently if a union has a common missing residue at each prime, **all these box bases are congruent modulo 42**: the missing residues at 3 and 7 force equality of b modulo both, and all differences are even. Two different bases then differ by at least 42, and since each box spans 40, their union spans at least 82. This uses different geometry from the cap-ten two-switch census, where no prime-five factor is active.

Equality is attained with bases 0 and 42. The displayed union is
`0,10,18,22,30,40,42,52,60,64,72,82`.
Any selected corner has raw gaps at most 12 and the same first difference row (the intervening gap is 2). The union misses a class at 2,3,5,7,11 by direct inspection; larger primes exceed its twelve labels. At q=5 the fixed classes are 0 and 2. Choosing 22 instead of 18 for the first box uses an already occupied class; choosing 60 instead of 64 does so for the second. Thus the vacancy table in the order `(22,60),(18,60),(22,64),(18,64)` is (3,2,2,1), with joint cross-ratio 3/4. Independently erased switches are not arithmetically independent even in this minimal fixed-cap bank.

There is also a lower bound for more switches. Fix a missing residue t modulo 5. A box union uses b,b−2,b+2, so its base residue must be t−1 or t+1. Consecutive bases differ by positive multiples of 42. A transition between the two base classes in one direction requires a multiple at least 1, its reverse requires at least 4, and staying put requires at least 5. Over k=m−1 transitions the minimum total number of 42-steps is 5 floor(k/2)+(k mod 2): pair opposite transitions for cost 5, and leave at most one unpaired cheap direction. Therefore the span for m boxes is at least
`40 + 210 floor((m−1)/2) + 42 ((m−1) mod 2)`.
This last lower bound is attained for m=1,2 as a bound on common-union boxes, but no claim of general sharpness is made. The remaining larger-prime constraints and the filler cap can strengthen it.
