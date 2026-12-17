# Five-gram slot ten: exact counts at lifted one-exception periods

Let W=3·5·7·11·13·17·19. For width-15 wheel-admissible five-gram records, let a fixed Boolean sensor of gap ten be periodic with period m=15k away from its single allowed exception at the actual value 2. If gcd(m,W)=15, then exactly **2^(10k−1)** such sensors work up to interchanging the two outputs. This holds even with separate legal starts. In particular period 30 gives 524,288 rules, and period 45 gives 536,870,912. The count includes rules with smaller minimal period; restricting to *least* eventual period m gives **sum over d|k of μ(k/d)·2^(10d−1)**.

## Why the five witness families fill entire fibers

Use [the five pumped witness pairs and the period-15 base count](https://github.com/eliottcassidy2000/math/blob/06e299dfbb5a82f001d3e951a970979cd15f2dc4/research/gilbreath-fivegram-slot-ten-minimal-period-five-and-all-four-optimal-bits.md). Their free gap can be replaced by any sufficiently large integer agreeing with its witness value modulo W. Indeed, the two tapes have identical pinned ends and total, so their full-gap offset sets share the first six and last six sites. The union thus has at most 20 sites. Every odd prime above 19 is automatic, and doubling makes 2 automatic. At the remaining odd primes the W-congruence preserves the known allowed common starts. The affine first-hit calculation holds for every sufficiently large input, not just for numbers in the originally stated 31# progression. Therefore the CRT with m forces the entire class of background residues congruent to the witness free value mod gcd(m,W)=15 to oppose the corresponding small anchor. Conversely the [independent-wheel necessary table](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) says every potentially confusing pair is either the literal 4–10 edge or one of exactly those anchor/fiber incidences. The shared-wheel witness lower bound and separate-wheel upper bound match.

## Count

Normalize the actual output at 10 to one. Then the literal edge fixes the output at 4 to zero; neither is an exception. Write F_r for the k residue classes modulo m reducing to r modulo 15. The five witness families force:

- F6 all one; F9 all zero.
- F14 constant and opposite the actual bit at 8.
- F0 constant and opposite the actual bit at 16 (the class of this anchor reduces to 1 modulo 15).
- F2 constant with its bit reversed only at actual value 2.

The first four fibers impose 4k independent constraints on the m background bits, and the fifth imposes k−1. The fixed actual bits at 4 and 10 impose two more. The background bits at residue classes of 8 and 16 are outside the five constrained fibers, and all those distinguished classes are separate, so there is no hidden rank loss. The dimension is 15k−4k−(k−1)−2=10k−1. The background uniquely determines the exception and is itself uniquely determined by the eventual tail.

To count least periods among these sensors, any smaller least eventual period d must divide m. Since gcd(d,W) divides 15, there are only three non-15 cases: if this gcd divides 3, the pumped rays anchored at 4 and 10 hit a common tail class (their starts differ by 18), contradicting the literal edge. If gcd(d,W)=5, normalize the bit at 10 to one again. The 4-ray forces the whole class 1 mod 5 to read one, including the actual 16. Then the 16-ray forces the whole class 0 mod 5 to read zero, contradicting actual 10. Thus any such least period is 15d with d|k; Möbius inversion gives the formula.

The result does not classify periods containing a new wheel prime such as 7 or 11, and makes no assertion about realized consecutive-prime tapes.
