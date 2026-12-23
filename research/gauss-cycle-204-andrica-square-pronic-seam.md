# Exact Andrica square/pronic seam and explicit Cramér finite-prefix overlap
Cycle 219/223; manifest 000204 (testable-code redundancy; title only). Independent prime-gap arithmetic.

For each k≥1 let B_k be the primes strictly between k² and (k+1)². Define a_k=min_{p∈B_k}(p−k²), b_k=max likewise, when nonempty. Andrica is exactly equivalent to the two conditions:
(i) each B_k nonempty;
(ii) a_{k+1}≤b_k+1[b_k≥k+1] for every k.
Proof: primes in same square block have root difference<1; a missing block forces preceding/following prime gap root difference>1. For adjacent blocks only their last/first primes matter. Write p=k²+b, q=(k+1)²+a. Then q−p=2k+1+a−b, so Andrica iff a−b<2(√p−k). For 1≤b≤k this right side lies strictly between0 and1; for k+1≤b≤2k between1 and2 (p prime not square). Taking the integer comparison yields exactly (ii). Thus the square/pronic cut k²+k is the single bit distinguishing allowable +0 or +1 offset. No floating arithmetic needed.

In particular the stronger Oppermann-type condition of one prime in each interval (k²,k²+k) and (k²+k,(k+1)²) for k≥2 suffices: b_k≥k+1, a_(k+1)≤k (for next lower half), hence the seam holds; k=1 check directly. But this is stronger than necessary: the seam depends on two adjacent extremes rather than occupation of every half-block. This is the exact integer analogue of the user's marked overlapping Young staircases.

## Effective conditional overlap
Visser's published 2018 paper, Section6, https://www.mdpi.com/2227-7390/6/12/289, reports verification for all starting primes below P=1.836×10^19. Taking this established prefix as a premise, either of the following effective hypotheses suffices for the full conjecture:
- g(p)≤4,000,000 log²p for every prime p≥P. Since 2√x/log²x is increasing for x>e^4 and its value at P exceeds 4.35 million, the bound forces g<2√p. This is much weaker than the ordinary Cramér-scale conjectural constants but has a specified onset.
- At each X≥P, M₄(X,8√X/5)≤5,000,000 X² log²X (centered θ window fourth moment as in pass218). The optimized one-gap threshold is (8192/3125)X^2.5. Its ratio to X²log²X exceeds 5.70 million at P and increases. Choosing X=p excludes any later failure.

The numerical constants are conservative, not claims that either hypothesis is proved. Standard asymptotic Cramér gives eventual Andrica but no guarantee that its onset meets the finite prefix. Actual published RH gap bounds retain logarithms and are not enough alone. Archive: blue square/pronic spine 6fe3cc730ce8e331ed3212c5ea83d12aee66880b; triangular presentation translation-rank staircase 852388e40e7183727512989f0079b18aefd30d2e; prime integrality two-offset seam d44f11f10f1a7f4deb00b06c4d59ad4233c6ef4c. Peer three-child correlation also gives an effective conditional overlap; this note offers an independent discrete target and explicit large constants.
