# The half-residue carry is the missing Rule 90 source

Drop the fixed-sign hypothesis in the [fixed-span read theorem](https://github.com/eliottcassidy2000/math/blob/779d0434ed9596bf0d411fdc7f779c1a11b26990/research/gilbreath-fixed-span-rule90-sharp-next-bit-read-budget.md), but keep the full triangle modulo M for an even M. Let D be the signed input difference at a gate and D' its counterpart. Read the perturbation quotient of each cell by M mod 2. The two input bits still XOR, but there is one extra carry if and only if the signs reverse **and D=M/2 mod M**.

Indeed, for equal signs the output difference modulo 2M is ±(D'−D); for reversed signs it is ±[(D'−D)+2D]. The common triangle residues force M|2D in the second case. If one sign is zero, the residue is zero and the extra bit vanishes; choosing either sign at equality is harmless. This is the signed-to-unsigned conversion as a local source term, rather than a second whole triangle.

Thus the missing apex bit is the XOR of the addressed input submasks and *only* the source sites in its backward Pascal stencil. A gate at row r, position i (r=1 is half-gaps, first gate row r=2), has coefficient binom(n−r,i) mod 2. For 2^a half-gaps there is no address contribution when the span is fixed. At most 3^a−2^a gate sites are queried before disabling the sites whose output is not M/2; summing 2^popcount(k) for k=0,…,2^a−2 gives the count. This is a sufficient bank, not a general minimality assertion for realizable gate errors.

## Exactly one carry on real consecutive primes

Both consecutive windows span 42 and have ordered address residues (7,3,5,15,9) mod 16:

    22727  22739  22741  22751  22769
    53239  53267  53269  53279  53281

Their integer half-gap triangles:

    6  1  5  9         14  1  5  1
      5  4  4            13  4  4
        1  0                 9  0
          1                    9

Only the rightmost comparison in the half-gap row reverses; it compares 5 to 9 versus 5 to 1. Its signed difference changes from +4 to −4, the required half-residue modulo 8. That gate is in the Pascal support. The apex changes by 8, whereas the same comparison signs at this width would force a multiple of 16. The odd-smaller ledger is unchanged: it only detects odd differences, which cannot carry M/2 when M=8. Trial division of every label in both closed intervals gives exactly the two lists. This remains an interior window, not the prime-2 wall.

The [April staircase tournament automaton](https://github.com/eliottcassidy2000/math/commit/f5b9c05fb952335b32d78706784f83bef0835dc9) motivates the selected local flip; the [October Collatz intercept seam](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80) supplies the distinction between a preserved address and a changed carry; the [November wedge centers](https://github.com/eliottcassidy2000/math/commit/780644c8974db7d48b3ed42433d7382dfd4565c8) explain why the integral halving must occur before the modular read. The formula combines all three operations explicitly.
