# A full two-slot ternary trade with invisible apex has sharp span 70

The [span-80 isolated-trit witness](https://github.com/eliottcassidy2000/math/blob/ee7bbb825e7da9128674e3e045e8079632537025/research/heraclitus-gilbreath-ternary-full-isolated-trit-global-span80.md) holds eight carry trits fixed and changes the ninth. Instead require the **exact integer apex to stay fixed**. Can two prescribed trits each traverse all three values while the other seven stay fixed, with common mod-9 prime marks and lower ledgers? Yes, and the **global minimum span is 70**. This is different from the [span-54 three-mask fiber](https://github.com/eliottcassidy2000/math/blob/cf08ecf84ccde113125023c83420f83f6818bd85/research/erdos-gilbreath-ternary-three-masks-fixed-apex-sharp-span54.md), which does not prescribe two coordinates to traverse all three values.

## Consecutive-prime attainment, in two phases

Each listed start plus the offsets on its row gives all consecutive primes in its closed interval. All six intervals were checked site-by-site by trial division up to square root.

| Physical offsets | Start = 4 mod 9 | Start = 7 mod 9 | (L,S_0,S_1,apex) |
|---|---:|---:|---|
| 0,4,6,10,22,24,36,42,66,70 | 72761927737 | 7598159557 | (−562,188,31,0) |
| 0,4,6,10,22,24,36,60,66,70 | 19927931917 | 18558068587 | (−238,116,1,0) |
| 0,4,6,10,22,42,54,60,66,70 | 48512118037 | 99912757327 | (140,−136,22,0) |

Use the [ternary carry ledger](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md): L is the ordinary eighth difference of the half-gap word; S_v is the sum of negative parts signed by their Pascal coefficients of valuation v, divided by 3^v. The apex is L+2S_0+6S_1. The common lower residues are (L mod 9,S_0 mod 9)=(5,8). The first-carry vectors in row-major order are

    (0,0,0,0,2,0,0,0,0)
    (0,0,0,0,0,0,0,1,0)
    (0,0,0,0,1,0,0,2,0).

Only (t,i)=(1,4) and (4,1) vary, with their ordered pair running through (2,0),(0,1),(1,2). Their signed unit-part coefficients are 5 and 1, so the two trits conserve 2x+y mod 3. The exact integer replay shows that even the full apex, not just its mod-9 value, cannot distinguish them.

## Global lower certificate

Enumerate ten-element half-offset shapes x=(0,x_1,…,x_8,N) in strictly increasing order, for 9≤N≤35. The following is sufficient pseudocode.

    for N in 9..35:
        buckets = empty dictionary
        for each x as above:
            reject if x fills every residue modulo 3,5,7 or 11
            (also include the four actual windows starting 3,5,7,11)
            g = successive differences of x
            L,S_0,F,apex = depth-eight ternary replay of g
                F is the nine first-carry negative parts modulo 3
            key = (x modulo 9, L modulo 9, S_0 modulo 9, exact apex)
            buckets[key].insert((x,F))
        for each bucket and each pair of distinct vectors F,G:
            J = positions on which F and G differ
            if |J| != 2: continue
            look for a third vector H equal off J,
              and at each coordinate of J different from both F and G

The sieve is necessary for all starts greater than 11, and testing the four exceptions covers every odd-prime start. To run it efficiently keep a residue bit mask at each stage of the increasing half-offset recursion; initialize each mask with the two endpoints and prune whenever a mask is full. At N=35 it accepts 104,408 wheel shapes. No bucket below N=35 qualifies; at N=35 exactly one unordered triple of shapes qualifies, the triple displayed in the table. Matching relative x mod 9 is equivalent to matching all absolute prime marks once the three starting residues mod 9 agree, since multiplication by 2 is invertible mod 9. Thus the shape lower bound covers every actual candidate and the trial-division table attains it.

For the witness search, enumerate starting classes of each of the three qualifying shapes modulo the product of primes through 23 by successive residue lifts, and test starts in those classes for the selected sites and for intervening composites. This accelerates witness discovery only; neither bounded searching for starts nor any unproved prime-tuple prediction is used in the global lower bound. These are interior prime windows, not counterexamples or a proof at the prime-2 wall.
