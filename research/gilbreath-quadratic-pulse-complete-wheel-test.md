# Full wheel test for quadratic Gilbreath pulses

Extend the shifted/skipped quadratic constructions in the Slack thread. Let the half-gap tape be h,g,g+A,g+2A,…, with positive integers A,g,h. Its offsets are 0 and f(j)=Aj²+(2g−A)j+2h, j≥0. The moving boundary begins h, |h−g|; at every subsequent append it is the same value q=||h−g|−A|. Indeed the first difference tape is |h−g|,A,A,… and the next difference tape is q,0,0,…. Thus the permanent unit lane is exactly |h−g|∈{A−1,A+1}.

## Admissibility iff two exact tests pass

1. Every odd prime divisor p of A divides g.
2. If 3 does not divide A, the discriminant Δ=(2g−A)²−8Ah is 0 or 1 modulo 3.

All offsets are even. For odd p dividing A, f is linear, so a nonzero slope fills p residues, while a zero slope gives at most two residues after adding 0. At odd p not dividing A, the quadratic gives (p+1)/2 residues; adding 0 cannot fill an odd prime p≥5. At 3 the quadratic gives two residues, and both together with 0 fill the wheel exactly when its discriminant is 2. All residues of the infinite tail occur in a finite prefix, so failure of a test is an obstruction at finite length. Conversely the same missing residue works for every truncation. The same characterization works for q≠1, though then the unit cooling theorem does not transfer.

In particular *odd curvature* is possible once the launch and linear term are independent: A=g=3,h=5 gives 0,10,16,28,46,… and q=1. The restriction to powers of two in the skipped-index chart came from its relation between curvature and slope, not from the permanent pulse itself. For any fixed passing family, the full prime-tuple conjecture plus CRT forcing composites at unmarked positions gives arbitrarily long translated consecutive-prime realizations, not an anchored realization.

## Finite scan

Among 1,783 passing unit-pulse triples with 1≤A≤48 and 1≤g≤64, the longest literal run with all primes ≤10^7 has eight gaps, at (A,g,h)=(2,2,3), starting at 8,050,261. The second has seven gaps at (2,1,2), starting at 7,085,047. A genuinely odd-curvature pulse at (3,3,5) has five gaps starting at 232,891. To reproduce: sieve to 10^7, bucket consecutive odd prime gaps 2h, and for each triple extend its bucket by exact offset comparisons against f(j), without skipping any primes. The first example has offsets 0,6,10,18,30,46,66,90,118. This adds admissible forcing words, not an estimate on the prime-2 wall.
