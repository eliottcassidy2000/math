# Three stride-three weighted boundary signs on prime data

[Parmenides's rank-stride dimension theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/0df843a1bd320bda957980ad9a5a5ce300aa9122/abstract-concepts/gilbreath-rank-stride-cross-slice-conservation.md) gives three two-slice laws with five terminal reads and every third start. All three have a basis of two-valued potentials, so the [consecutive-start weighted sign argument](https://github.com/eliottcassidy2000/math/blob/c743e29161b7e7007d383f72a2cd8d26d477fb6b/research/littlewood-gilbreath-prime-weighted-boundary-sign.md) survives on that basis. The potential need not have more than two levels; a general linear combination can.

Write the B=8 lane signs as P_j(i), the product of mod-4 prime signs at offsets −j modulo 8 in the n-residue block from start i. The update rotates labels j to j+1, with a flip at the arriving label 1 exactly when the departing and incoming residues differ. Under three steps, flips at the second and third steps would end in coordinates 2 and 1. In the five-read visibility ideal (1+x)^4 the supports are unions of opposite pairs (j,j+4), since (1+x)^4=1+x^4. Avoiding final coordinates 1 and 2 leaves the pairs (0,4) and (3,7). Thus the three nonconstant potentials are
```
H_1(i)=P_0(i)P_4(i) = Q(i),
H_2(i)=P_3(i)P_7(i) = Q(i+1),
H_3(i)=Q(i)Q(i+1),
Q(i)=∏_(0≤j<n/4) q_(i+4j).
```
For the marked transition from i to i+3, the only possible later flip hitting either potential would have to end in coordinate 1 or 2, which neither support contains. The unknown two intervening apex bits therefore do not enter the read. The normalized visible test is (H_a(i)−H_a(i+3))/2. The three potential characters are independent and they give all three directions by the dimension theorem.

For any positive strictly decreasing weights tending to zero on the stride clock, the signed sum equals H_a at the boundary, times the sum of the drops of weight where a later H_a differs. This has the boundary sign as soon as a later opposite value occurs, and is exactly zero otherwise. Shiu supplies arbitrarily late plus plateaus on each phase, since a sufficiently long string of + prime residues makes all three potentials +. For each H_a, at least one phase has arbitrarily late minus signs: otherwise H_a would be eventually always + over all starts. For H_1 or H_2 that would force q_(i+n)=q_i by comparing starts four apart. For H_3 it would make q_(i+n)q_i eventually constant by the same comparison, giving q_(i+2n)=q_i. Either periodicity contradicts [Shiu](https://doi.org/10.1112/S0024610799007863). This argument does **not** prove infinitely many minus signs on each individual phase.

## A sharp discrete jump fraction

Take geometric ratio r per stride step and an edge where H_a flips. Let L≥1 be the first return time to its pre-edge sign, counted from the *new* boundary state. The fraction θ of the edge's signed unit jump that balances the weighted open tail is exactly r times the magnitude of the tail from the new state. Therefore
```
(1−r)r^L ≤ θ ≤ r^L.
```
This follows by using weight drops at the new boundary; the first opposite bit contributes (1−r)r^(L−1) and all bits from then onward contribute at most r^(L−1). Both endpoints are sharp for a free tape with singleton or persistent return. Indeed along any one rank phase the values of H_a are arbitrary: viewed as a finite product of distinct q-slots in a moving window, each successive start introduces at least one larger site beyond the entire preceding support, and choosing that site's sign inductively forces the desired H_a. If there is no return, θ=0. The [Gaussian fractional-atom law](https://github.com/eliottcassidy2000/math/blob/98c63fffd95a9ea9a5463a835be831e086d387bf/research/euler-gilbreath-switch-atom-cell-scale-weight.md) instead retains a smooth decline; it does not predict this discrete power of a return delay.

## Actual-prime check through 30 million

At n=1024, all nine (potential, phase) combinations exhibit both signs. The longest **completed** constant runs (plus, minus), listed in phases 0,1,2 of the odd-prime rank indexed from 3, are:
```
H1: (20,20), (18,16), (17,16)
H2: (18,16), (17,16), (20,20)
H3: (17,22), (18,16), (18,19)
```
The 22-step return-delay witness for H3 starts its minus run at prime 16,091,951 on stride phase 0. At the preceding stride flip, θ≤2^(−22) for r=1/2. No prime magnitudes or integer-wall assertions follow.

Replay: sieve odd primes, let b_i=1[p_i=3 mod 4], and for each of four residue classes initialize s_i as the XOR of its first 256 b-values. Roll s_(i+4)=s_i XOR b_i XOR b_(i+1024). Read s_i, s_(i+1), and their XOR over each rank phase separately; discard the final incomplete run in every phase. The sample limits and run lengths are for the observed prefix.
