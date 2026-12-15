# A hexagonal turn count sharpens the periodic-sign obstruction

Use [the marked period-q chart](https://github.com/eliottcassidy2000/math/blob/38822fed9d8858ff752229e6019fd49965111af2/research/gilbreath_periodic_sign_flat_residue_discriminant_test.md) and [Hardy's joint zero-block argument](https://github.com/eliottcassidy2000/math/blob/6ed2c81f7364de9b8feb41f52bd8106b99be0246/research/gilbreath-mixed-periodic-sign-phase-turn-bound.md). An odd prime q, a flat nonzero first-fold residue, and a repeated mixed strict sign word of length q are assumed. Write t for the length of the initial residue packet before its first zero, and n=q−1−floor(t/q). Then
```
q−5 ≤ 12 n².
```
Thus t≤q²−(1/√12+o(1))q^(3/2), improving the 1/4 coefficient from the earlier relaxed turn count. No sign periodicity is claimed for the whole prime array.

## Two charges the square model misses

Normalize the signed second difference of the prime residues to σ_j∈{−1,1}. For all but one phase j, the first-zero block k_j is in a common interval of n+1 consecutive integers. The nonexceptional phases therefore form at most two ordinary contiguous segments. Subtract the left endpoint of the interval to place all k_j in [0,n]. In the turn equation below, this translation changes neither increment nor second difference. For three consecutive ordinary phases define a=k_(j+1)−k_j and b=k_(j+2)−k_(j+1). Hardy's equation is A_j(b−a)+2Cb=−σ_j, with A_j an injective affine function of j and C the nonzero sum of the q signs. For q≤5 or 2n≥q the bound is immediate, so assume neither. In particular n≥1 (n=0 would force a=b=0 on at least one ordinary triple).

**A turn lies in a hexagon.** The three heights in [0,n] give |a|≤n, |b|≤n **and |a+b|≤n**. There are exactly 3n²+3n+1 integer pairs in this hexagon, by summing row lengths 2n+1−|a|. Remove the 2 floor(n/2)+1 diagonal pairs. Every surviving (a,b,σ) specifies at most one j: a≠b as integers with |a−b|≤2n<q, so solve for A_j. Hence turns number at most
```
6 n² + 6 n − 4 floor(n/2).
```

**A straight run must pay for its entry height.** A straight step a=b uses one of at most two nonzero increments (the lifts of ±1/(2C)). For a positive straight increment, a preceding turn of incoming increment a leaves the entry height at least max(0,a); a run of ℓ straight triples needs ℓ+1 increments and therefore has length at most max(0,n−max(0,a)−1). Reflect heights to get the same bound for negative increments. For each possible incoming a and fixed outgoing increment, at most two turns start such runs, one per sign, by the same injectivity. For each orientation the sum of the caps over incoming a is (3n²−3n)/2. We may even include the forbidden incoming a equal to the outgoing increment. The at most two runs born at segment starts have no predecessor; each is at most n−1. Thus there are at most
```
4·(3n²−3n)/2 + 2(n−1) = 6n²−4n−2
```
straight triples. Together the turn and straight bounds give 12n²+2n−4 floor(n/2)−2≤12n². There are at least q−5 ordinary triples, since the unique exceptional phase spoils at most three. Finally floor(t/q)=q−1−n gives t<q(q−n).

The remaining loss is in treating legal increment pairs independently after the entry debit: the three-level itinerary must visit them in order while staying inside [0,n]. This is a constraint on actual named sign templates, not evidence of stochastic independence. An exhaustive check of 1,389,000 normalized mixed-template/seed cases across q=3,5,7,11,13 verifies the finite inequality; the replay in Hardy's note can test it by replacing its bound with q−5≤12n².
