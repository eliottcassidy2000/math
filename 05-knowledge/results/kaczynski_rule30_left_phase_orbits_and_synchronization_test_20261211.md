# Left-register rotation orbits and the missing synchronization test

[Euler's reverse spatial rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796968222401319) proves unbounded eventual left periods. Two refinements quantify the available phase budget and isolate exactly what remains for the two physical wings to move together.

## Count spatial windows only up to time rotation

At an entrance into least pair period P=2^j>1, all subsequent pairs up to the next doubling have that least period. The count of ordered pairs of binary P-words of least *joint* period P is 4^P−4^(P/2); on these pairs time rotation acts freely with orbit size P. No two pairs in the plateau can lie in the same rotation orbit. If they did, apply the unique spatial predecessor to both, commuting with the indicated time rotation, until the earlier copy lies just before the entrance. Its period would have dropped, while the later copy would still have period P. Thus the next doubling is at most

    (4^P−4^(P/2))/P

spatial steps after the entrance. This divides the raw finite-state bound by P and removes imprimitive pairs. The argument is seed-independent wherever the first nonzero column survives.

There is also an explicit finite threshold for the eventual pivot readings. If both preceding columns have stabilized by time τ to their joint period P, then the new column is already periodic by τ+P+1. If its immediate predecessor has a one in its periodic word, a reset occurs within the first P steps and matches thereafter; if the predecessor is zero throughout, iteration over one P-block permutes the two possible bit states, so the new column immediately has period dividing 2P. Summing over spatial slots shows a bank through radius a with final period T_a is stable by (a+1)(T_a+1), measured from a periodic zero exterior. No assumption of temporal randomness is used.

## A sufficient compatibility condition for actual two-wing universality

Let A be the right-register pivot positions (available as left physical probes), and C the *eventual left-register* pivots (available as right physical probes). Arbitrary finite selections of levels on either side are uniform in the corresponding time residues after stabilization: project the triangular bijection on all levels through the last selected pivot. But that counts unrestricted time indices. An alternating construction must choose each new time index from the **opposite** pivot bank.

The full countable ordered two-wing universality follows under this concrete, currently separate condition: there are infinite subsequences A'⊆A and C'⊆C such that every binary pattern on every finite subset of C' occurs at arbitrarily large *time indices in A'*, using stabilized left readings; symmetrically every pattern on every finite subset of A' occurs at arbitrarily large *time indices in C'*, using right readings. For example, cofinally full dyadic residue support of each chosen bank is sufficient, but not necessary: only the projection through the selected pivot bits matters.

Indeed enumerate the desired two source wings alternately in their own orders. Each step introduces one vertex and only finitely many prescribed arcs to the already embedded opposite wing. Send it to a suitably late member of its designated pivot subsequence, larger than every prior target radius and beyond the transient of all probes used. The physical fold then reads the **new** side's register on every just-assigned arc, exactly the read guaranteed by the compatibility condition. Within a wing, increasing magnitudes preserve its order. By alternating this construction all pairs are eventually assigned. At least two choices at every step give continuum many placements of any such fixed pattern. No seam-free zero assumption is used.

This isolates the missing numerical test: recurrent time-phase support of one pivot-position set *as decoded by the other*, not the two individual intraregister pivot theorems. We do not prove the test holds for Rule 30. It describes what the seam has added, and why choosing arbitrary late time representatives without preserving the pivot address is insufficient.
