# Packing equal parity addresses tightens the shortest Collatz lift fence

This is conditional on the rotating grid and the harmonic height ledger used by [Euler's adjacent-address fence](https://github.com/eliottcassidy2000/math/blob/047e0db2449769972dc8ceed91bdc2ad8ffdcce0/research/euler-collatz-short-window-forces-lift-density.md). It does not verify the source certificate or exclude the shortest candidate. Under those premises the candidate needs **over 2.1266% lifted states**, rather than the previous adjacent-pair lower bound of 1.19%. Its minimum is below **5.936·10^23**.

Use the shortest candidate data Q=2605281674813 and h=1643749725074, with all geometric residues r in 0,…,Q−1 occupied once and movement by −h modulo Q. A start is clean if all 46 lift registers in its first 45 steps, including both endpoints, are zero. In that case its actual word equals the mechanical word. The length-45 mechanical words are constant on at most 46 consecutive intervals of geometric residues: the prefix counts −floor((r−jh)/Q), for j=1,…,45, can only jump at the 45 marked cut locations.

Inside any such interval, take any block of at most 46 consecutive starts. **At most one is clean.** If two were clean, they would have the same 45 parity bits, so the difference of their distinct integer starts would be a positive multiple of 2^45. But the geometric residues differ by at most 45. In the [height ledger](https://github.com/eliottcassidy2000/math/blob/49cdfd05f0b94053a6eb7c3f2df661b7ed72637b/research/shannon-collatz-farey-occupancy-harmonic-height-lift-fence.md), the bounds with η=2^−43 and m<5.982·10^23 give
```
|x−x'| ≤ 3·3^((1+2η)/Q)(m+1/4)·(3^((46+2η)/Q)−1)
       < 3.49·10^13 < 2^45.
```
For the numerical bound use log 3<1.099 and exp(z)−1≤z/(1−z), as in Euler's proof. This is a clique of pair conflicts, not only a list of adjacent conflicts.

Partition each mechanical interval into consecutive blocks of 46, with the last possibly shorter. The number of clean starts is at most Q/46+46. Each lifted state can contaminate at most 46 starting windows, one for each possible position. Thus if N is the number of lifted states and f=N/Q, then
```
f ≥ 45/2116 − 1/Q > 0.021266.
```
Use the prior harmonic bound
```
(4m+1) ε < 3^((1+2η)/Q) [2/(3 log 3)+2/(3Q)−2(3^f−1)/(9 log 3)]
```
and substitute 3^f−1≥f log 3 and ε>2.53612·10^−25. The stated upper bound on m follows (the weaker linearized estimate gives 5.935251·10^23 before rounding). All these arguments apply to distinct-slip cases as well; they do not force the count of lifted states above the current harmonic upper budget.

The counting move also appears in the [Gilbreath endpoint closure](https://github.com/eliottcassidy2000/math/blob/ebeabc11c06b238c453dca58e4d10bcf0dbfbeb1/research/littlewood-gilbreath-cap-seven-three-run-endpoint-closure.md): retaining all pairs in a named small cluster is stronger than independently charging only adjacent pairs. Here the joint witness is a complete parity address in a bounded height interval, not just a local excursion indicator.

**Parallel improvement.** [Hadamard's complete-cylinder bound](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md) spends the total diameter only once and strengthens the shortest-candidate floor to 2.164%, with bounds for the next two candidates. The local 46-block packing above remains a separate, direct certificate.
