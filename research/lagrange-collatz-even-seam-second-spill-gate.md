# True Collatz: even reserves through the second spill

This extends the [odd-reserve gate](https://github.com/eliottcassidy2000/each-problem/commit/c7dbd01bf9d28e6189b3b143cf9648fe74375e62) for the accelerated map S(x)=oddpart(3x+1). Use its coordinates n=Nq−1, N=2^(m+1), q odd and positive, m≥1, and 3^m q−1=2^(2k)z for the even bad reserve v=2k≥2, z odd and positive. Put A=3^m, B=4^k, C=3^(k+2). The prior result gives entrance at S^(m+1)(n)=1+3·2^(2k−1)z. The next k−1 maps are exact shifted quarterings, since 3(1+2^t b)+1=4(1+3·2^(t−2)b) for t≥3 and odd b. Thus

    x=1+2·3^k z,     S(x)=u=2+3^(k+1)z,
    S(u)=y=(7+Cz)/2^w,      w=v2(7+Cz).

The smallest positive odd predecessor of u is exactly x, so a predecessor check at u gives no new join. At y, however, the smallest odd predecessor is r=(Ly−1)/3 where L=2 if w is odd and L=4 otherwise. Indeed y≡2^(−w) mod 3, and choosing the least admissible positive exponent gives the smallest positive odd predecessor. When w≥3 this predecessor is strictly smaller than the actual incoming u. The exact tests y<n and r<n, with D=2^w, are respectively

    D(NBz+N−A) > A(Cz+7),
    3D(NBz+N−A) > A[L(Cz+7)−D].

If either is true, the start has a smaller point on its actual orbit or a smaller positive odd integer with its actual future. These do rule out a least positive counterexample at that start.

## Uniform certified profiles through ascent length four

For m=1,2,3,4 all k≥2,3,5,6 respectively already give x<n. The inequality is (NB−2·3^(m+k))z>2A−N, checked at z=1 and the first k in each row. The left coefficient then grows at least by a factor four each increment of k, since the positive term grows by four and the term subtracted grows by three.

Below those k cutoffs the following table gives a sufficient lower bound on w. At the threshold itself, D denotes direct descent and P denotes a smaller predecessor at y; above the threshold every entry has direct descent.

| m | k in increasing order, starting at 1 |
|---|---|
| 1 | 3D |
| 2 | 3D, 3D |
| 3 | 3P, 3P, 3D, 3D |
| 4 | 5D, 4D, 3P, 3D, 3D |

Exact threshold check: insert the least positive odd z with Bz+1≡0 mod A and Cz+7≡D mod 2D. Both tests are affine in z. For the chosen tests their slopes are positive, and the successful minimum-z values, in table order, are respectively 1632; 1008,33264; 28512,199584,409104,1792368; 3592512,2649024,10909728,887760,35612784. Above threshold insert twice that D and the least positive odd z with Bz+1≡0 mod A in the direct test; again its slope and value are positive in every cell, and increasing D only helps. The table claims sufficient coverage, not failure of all other joins below the thresholds.

## Density accounting within the same local sieve

Among positive odd starts the mass of m is 2^(−m−1), the conditional mass of even v=2k is 2^(−2k), and among these the probability w≥w0 is 2^(1−w0). This last statement follows from uniform odd z in the 2-adic residue chart; q≠0 mod 3, used to avoid earlier counted profiles, independently multiplies by 2/3. Keep the entire low-k tabulated range and the unconditional high-k even ranges for m=3,4 (high k at m=1,2 were already counted in the frozen audit). Their added disjoint mass is 1379/65536. The locally unresolved fraction of odd starts therefore drops from 19/192 to 15319/196608. This is only a local least-counterexample exclusion rate, not a density bound on divergent orbits or a convergence proof.

Checked the true orbit formulas for all relevant positive odd q<10000 and m≤4. The certified even cells gave 1,584 direct exclusions and 204 smaller common-future predecessors, including high-k cells already in the prior fence. Remaining low w and m≥5 are not resolved by this certificate.

The [Plasma fixed-weight row result](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L818-L861) concerns word frequencies under a finite sampling law. The masses above instead count deterministic residue guards for actual orbit joins. Neither justifies promoting a local frequency to a claim about eventual convergence.
