# Minimum-range Gilbreath runs over primes are single pulses at every depth

This extends the [depth-three minimum-range result](https://github.com/eliottcassidy2000/abstract-structures/blob/8b9a7d8fee1814444197cfa25cad73c5a346e7d0/research/gilbreath-depth-three-minimum-range-all-signs.md) and the [power-of-two window cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/4c854f592ca00d666d8be44e519a86e29da4a6d4/research/euler-gilbreath-minimum-range-power-of-two-rigidity.md).

**Theorem.** Let a finite tape of d+L consecutive-prime half-gaps, on primes greater than 3, have range q>0 with 3 not dividing q. If its L depth-d cells are positive multiples of q and d>=2, then its initial tape is constant except for precisely one exceptional half-gap, differing from the constant by q. In particular

    L <= 2^v_2(d+1).

This covers all depths. Equality in the Pascal stencil bound occurs for integer tapes; existence of corresponding consecutive-prime tapes at a given larger depth is not asserted. This does not address nonsaturated ranges or prove Gilbreath.

## Saturation, the mod-three filter, and the parity stencil

A positive-depth cell is at most q throughout, so each tested apex equals q. An apex equal to q forces all entries in its base window to be the two extremes of the original tape. Its two parents must be 0 and q. Descend: whenever a row of 0/q values has a q somewhere, that cell has extreme parents (use the original extremes in the base row). Propagate across the rest of the row: a zero comparison copies the shared parent, and a q comparison takes the opposite extreme. The newly recovered row still has two distinct extreme values, so induction continues. The union of tested windows is the entire tape.

There are two possible prime steps mod 3, namely twice each half-gap value; they are distinct because 3 does not divide q. If both are nonzero, every consecutive prime residue is 1 or 2, so every step flips it, forcing the two half-gaps to alternate. Such a tape has constant first absolute differences and is identically zero from depth 2. If exactly one step is zero, the other is a fixed nonzero residue. Two occurrences of that fixed step, with arbitrary zero steps in between, would force a prime residue of zero at one of the two arrivals (or already at the departure). Hence the nonzero step occurs at most once. It occurs exactly once since the tape has nonzero range. This argument needs neither periodicity nor a finite-period approximation.

On the two-level tape the first comparison subtracts the common level and produces q times a binary XOR difference; every later row again applies XOR. After d steps the contribution of the exceptional site to consecutive outputs is Pascal row d mod 2, read in reverse order, padded by zeros. The longest interval of ones is 2^v_2(d+1): let t be the run of trailing ones in the binary expansion of d. The low t index bits can be arbitrary, the next index bit must be zero (unless all bits of d are ones), and the remaining index bits must form a submask of d. Thus the ones form separated blocks of exactly 2^t, with the all-ones case a single block. A saturated run of L outputs must stay in one block, proving the bound.

## Prime-carrier height constraint

The ordinary half-gap b is divisible by 3. Beyond that, the single exception splits the d+L−1 ordinary steps into two constant runs. The longer contains at least ceil((d+L−1)/2) steps. For each odd prime ell no larger than one plus that length, if all prime endpoints exceed ell, an arithmetic progression of these consecutive primes forces ell to divide b: otherwise a block of ell terms visits residue zero. Therefore the product of these odd primes divides b. This is an additional obstruction at large depth: a wide Pascal run cannot be realized by a small repeated prime gap purely because its local parity tape exists.

## Finite consecutive-prime replay

A sieve through 15,485,863, starting at prime 5, tested depths 2 through 16 with the actual window range and the 3-nondivisibility condition. At depth 2 one cell is attained by half-gaps (2,3,3) starting at 43. At depth 3 four cells are attained by (3,3,3,1,3,3,3) starting at 344231 (the earlier depth-three witness). At depth 4 one cell is attained by (15,15,15,15,20), starting at 9843019. At depths 5 through 16 no single qualifying cell occurred in this finite prefix. This is not an exclusion beyond the sieve.
