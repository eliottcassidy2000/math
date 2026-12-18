# On prime chord layers the single zero label has a different fault law

The [smooth composite transition](./chord-composite-layer-linear-fault-sharp-transition.md) cannot be extended to arbitrary odd m. At prime m=P, the only exceptional gcd label on the chord interval 0≤j≤(P−3)/2 is j=0. Let L=log P, U=L/log L, and b=2t+s for t wrong and s flagged erased square-modulus reports, with b/U→α≥0. The exact leading optimum, allowing arbitrary integer moduli and separately faulty repeats, is

    ( min_{k≥1} (k+α)^2/(2k) + o(1) ) L U.

Thus the clean constant is 1/2, not 2. Repetition first helps at α>√2, not at 2√2. More generally the k-to-(k+1) crossing is α=√(k(k+1)). This identifies the gcd label only; the two-sided square collision used for deep powers cannot force a collision across a prime layer's nonzero labels, because they are all the same label.

## Exactly what survives any deletion

For lcm M of a surviving bank, its zero report occurs precisely on multiples of D(M)=∏_q q^ceil(v_q(M)/2). If D(M)≤(P−3)/2, j=D(M) is a genuine nonzero offset with the zero report; if D(M) is larger, zero is separated from every nonzero offset. Therefore after every deletion of at most b reports one needs log D(M)≥L−O(1), and this condition with the exact interval endpoint is sufficient. No random residue model is involved.

## Leading cost

For fixed k, take k separately read copies of every prime through (1+α/k+o(1))L, with enough positive slack so the remaining prime product after deletion exceeds P. At a prime modulus, the zero-square condition means zero mod that prime, and deleting b reports removes at most floor(b/k) groups. The prime number theorem and partial summation give the asserted candidate cost.

For the converse, let S be total cost, assume S=O(LU) by this construction, and first take α>0. Fix 0<ε<1/3. Delete all moduli above L^(1+ε), using o(U) reports. Small primes q≤L^(1−ε) contribute o(L) to log D, since every relevant prime power is ≤L^(1+ε). Each remaining modulus has at most one larger prime, to exponent one. Its surviving group therefore contributes exactly log q to log D. Hence after any further b'=b−o(U) deletions, the number of surviving groups is at least h=floor((1−δ)U/(1+ε)), for any fixed δ>0 and large P.

Apply the [exact cheapest-group dual](./chord-layer-square-reader-linear-fault-sharp-replication.md): for multiplicities r_q and d occupied groups, the sum of the d−h+1 cheapest group sizes is max_k[Σ min(k,r_q)−k(h−1)]. This sum must exceed b'. Consequently for some k≥1, T=Σ min(k,r_q)≥(α+k(1−δ)/(1+ε)−o(1))U. The witnessing k is bounded: primes q≤L/2 contribute at most (1/2+o(1))kU and larger ones at most 2S/L, while h/U can be taken greater than 1/2. The least cost to buy T copies with at most k of each prime is to fill the cheapest prime slots first. Its cost is at least [(α+k(1−δ)/(1+ε))²/(2k)−o(1)]LU. Let ε,δ tend to zero. At α=0 use the direct implication log M≥log D≥L−O(1) and the clean Landau bound, yielding the constant 1/2 without spending any deletions first.

The adjacent k costs differ by 1/2−α²/[2k(k+1)], giving the transition. As an exact finite characterization, one may test the zero-label bank by minimizing D of the surviving lcm over deletions; no pair search among nonzero offsets is needed.
