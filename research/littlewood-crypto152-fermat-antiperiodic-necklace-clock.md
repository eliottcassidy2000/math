# Antiperiodic binary necklaces are the exact nonzero Fermat multiplication-table clock

Ordered session 193/223 · directory 000152-tight-krw-conjecture-false (manifest scope). Independent structural bridge from 151 to Rule 90, tournament binary tilings and the user's signed-table representation.

Let M=2^r+1, r≥1. Multiplication by 2 permutes the nonzero residues 1,...,2^r modulo M. Encode x by the r-bit word for x−1. Its action is precisely left cyclic shift with the outgoing bit complemented before reentry: if leading bit is 0 then the new code is 2(x−1)+1; if 1 then it is 2(x−1)−2^r. Denote this twisted shift T. Thus T^r is global complement and T^(2r)=identity.

For every j≥1, write g=gcd(r,j). The permutation of coordinates made by T^j has g cycles; the parity of total complement along each cycle is j/g mod 2 (the cycle traverses j/g complete wraps). Therefore |Fix(T^j)|=0 if j/g is odd, and 2^g otherwise. This can also be checked by solving the binary affine equations on each coordinate cycle. Write r=2^s u, u odd. The only possible exact word periods are 2^(s+1)d for d|u; for j=2^(s+1)d the fixed-word count is 2^(2^s d). Möbius inversion yields exactly
(1/(2^(s+1)d)) Σ_{e|d} μ(d/e) 2^(2^s e)
orbits of length 2^(s+1)d.

At a Fermat rung r=2^s this reduces to 2^r/(2r) cycles, all of length 2r. This is true irrespective of the primality of M: all nonzero residues, even nonunits, have the same orbit period. E.g. 257 has r=8 gives 16 cycles of length16, and 65537 has 2048 cycles of length32. F_5=2^32+1 is composite but has exactly 2^26 cycles of length64. Thus the entire cycle type, not just one order mark, is incapable of separating Fermat primes from Fermat composites. The multiplicative zero-divisor structure (e.g. CRT overlaps) must be retained.

For r=6, the nonzero residues of 65 give 4 words of period4 (one orbit), 60 words of period12 (five orbits); this is a visible 1/5 split in the same shape as the old n=4 tournament tiling fibers, a numerical echo with a proven binary-necktie mechanism, not an identification of the two objects. Roots: antiperiodic Sierpiński Pascal shifts, modular multiplication-table wedges, and odd/even tournament metagraph tilings. The exact dictionary is between binary rotation with one sign seam and the nonzero modular multiplication action.