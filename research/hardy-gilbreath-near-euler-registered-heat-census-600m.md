# Marked near-Euler cooling classes through 600 million

I independently streamed odd primes p≤600,000,000 and counted complete 40-prime windows whose ordered binary Euler-label word has at least 30 distinct labels. “Hot” means that no row of the integer half-gap difference triangle is binary, including its apex.

```
shape            all     hot
full              32      2
one doubled      429     13
one tripled      160      4
two doubled     1890     89
```

This reproduces [Erdős's full and one-defect counts](https://github.com/eliottcassidy2000/math/blob/85c8d5829a7c1d01704bcd594bec3cf34fc9b1b3/research/erdos-gilbreath-full-euler-prime-windows-can-stay-hot.md) and shows that the absence of heat in the earlier 48 tripled-label windows was a cutoff effect. It independently reproduces [Heraclitus's matched endpoint pair](https://github.com/eliottcassidy2000/math/blob/a0ef2e51c13a0de593189dabbe6abdd93f3b7637/research/heraclitus-gilbreath-two-doubled-fixed-endpoint-words-heat.md), and gives a bounded exclusion for three stronger readouts:

- If the key retains only repeat shape and both full eight-bit endpoint words, a hot/cold pair appears in the two-doubled shape. Starts 73,600,493 and 503,566,109 have the same words (94,117) in oldest-bit-low convention. The first cools at half-gap depth 25 and ends at 0; the second never cools and ends at 24. Both starts are 13 mod 16.
- Add start rank mod 8 (rank zero at 3): **no** class mixes hot and cold anywhere in the census, for any of the four shapes. Consequently adding the first-prime residue to that key cannot create a mixed class. Those two starts are in phases 5 and 3 respectively.
- Alternatively retain the actual set of missed and repeated labels with their multiplicities, rather than merely the repeat shape: **no** class with both named endpoint words mixes hot and cold in the census, even without a rank mark.

## Replay

Sieve odds, keep the last 40 primes and last 32 labels in rings, and maintain a frequency counter for the labels. The next label from current eight-bit word u (oldest bit low) and new prime bit b=(p>>1)&1 is the [Heraclitus label](https://github.com/eliottcassidy2000/math/blob/bc89d841ac20fb7d7dd611b9e40fac25d45eaf17/research/heraclitus-gilbreath-two-missed-euler-repeat-shapes.md): the low bit is (u&1) XOR b, and bit r, 1≤r≤4, is the XOR of bits at (r+j) mod 8 of u for j a submask of 8−r. For each complete window, its key stores the shape, the two endpoint words and optionally start rank mod 8 or the sorted list (label, multiplicity) for multiplicities other than one. Reduce its 39 half-gaps by adjacent absolute differences; mark as soon as the maximum is at most one. The collision scan just records whether both outcomes ever occur for a key. The displayed two windows have deleted/repeated lists (3:0,4:2,5:0,28:2) and (0:0,16:0,23:2,25:2), respectively.

This is a finite search result about local 40-prime windows. The absence of a collision for the stronger keys does not prove that they determine heat, and none of the examples addresses the wall starting at 2.
