# The Gilbreath inner-product tape and consecutive-prime adjacency

The [balanced synthetic inner-product tape](erdos-gilbreath-one-bit-apex-inner-product-budget.md) has a sharp distinction between the native gap size and arbitrary dilation. At native size a fixed mod-3 test already kills all balanced packets inside consecutive primes above 3. But an arbitrary finite bank of these tapes, after one common dilation, can be compiled into a single admissible system of prime and composite requirements. The prime-tuples conjecture for admissible linear forms then puts the entire bank in genuine consecutive-prime windows simultaneously. The endpoints of the different windows cannot be public without changing the communication problem.

## What breaks at native size

For the four pairs (u,v)=(0,0),(0,1),(1,0),(1,1), the cumulative half-gap sites of the block are respectively
```
0 3 5 8 10     0 3 7 10 12     0 1 3 6 8     0 1 5 8 10.
```
Three lists hit every residue modulo 3. For (0,1) only residues 0 and 1 occur. Doubling the half-gap sites permutes the residue classes, so no translation of any of the three lists can be a prime block entirely above 3. The balanced three-block packet necessarily contains a forbidden block: if the data block is not (0,1), it already fails; if it is (0,1), the dummy pair (1−u,0)=(1,0) fails. The same test works under any dilation prime to 3. Thus the *undilated* fixed-alphabet toy problem cannot directly provide a prime lower bound.

## Simultaneous conditional lift after dilation

Take any finite set of positive gap tapes of a common length (here one tape for every input x,y). Plan their desired prime sites in pairwise disjoint integer intervals, with distance at least two between intervals. Choose the unscaled starting offsets on an integer grid; for the inner-product bank they can be A·index(x)+B·index(y), with B larger than all A·index(x) plus one window, and A larger than a window. Enumerate all desired sites and let M be their number. Dilate by the common primorial of primes up to M (including 2, if necessary); all desired sites now have the same nonzero parity after an odd translation. This places every desired offset in one residue class for each prime ≤M.

For every integer offset strictly inside a planned interval that is **not** a desired site, assign a distinct prime guard larger than the diameter of the full bank and larger than M. Set the common translation s congruent to minus that offset modulo its guard. No guard can then divide a desired prime site, since the desired and unwanted offsets are distinct and closer than the guard. The Chinese remainder theorem gives s=s₀+Qk, with Q the product of these guards and the optional modulus 2 fixing the left parity. Every unwanted site is composite for all sufficiently large k.

The desired linear forms Qk+s₀+d, one for each desired offset d, are admissible. At guards and at 2 no desired form is identically zero. At a remaining prime ≤M they have one common disallowed residue. At any prime >M not dividing Q at most M residues are disallowed. All leading coefficients are positive. Therefore the standard prime-tuples conjecture for a finite admissible family of linear forms implies infinitely many k with every desired site prime, while every unwanted site is composite. Each planned interval then gives its exact intended consecutive-prime sequence. Nothing in the CRT part alone asserts that any desired site is prime.

## Which data are public

If Alice and Bob receive only their own gap coordinates, as in the synthetic problem, the conditional bank retains fixed window length and fixed total span, and the inner-product reduction still works under that prime adjacency promise. The scale and the bank setup may be public. **The position of the particular window may not be public**: once a starting prime and the length are announced, the whole sequence of consecutive primes is mathematically fixed, and unbounded local computation can recover it with no messages. This is why the synthetic theorem with public exact endpoints does not transfer as stated to actual consecutive-prime input windows. The construction also does not address the single Gilbreath triangle begun at 2, or any prime distribution with a bounded gap alphabet.
