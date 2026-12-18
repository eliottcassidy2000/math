# On smooth composite layers, growing faults force the full square-reader price

Combine [Euler's native composite-layer tradeoff](./chord-composite-layer-native-versus-landau-fault-transition.md) with the [sharp replication law](./chord-layer-square-reader-linear-fault-sharp-replication.md). Let m be odd, all its prime factors m^{o(1)}, and put L=log m, U=L/log L. Offsets 0≤j≤(m−3)/2 are labeled gcd(m,j), from separately corruptible reports j² mod d_i costing Σd_i. If b=2t+s→∞ and b/U→α∈[0,∞), then the optimal cost is

    ( min_{k≥1} (2k+α)^2/(2k) + o(1) ) L U.

Thus the native gcd advantage on smooth composite layers disappears already with a growing sublinear fault budget. At positive linear scale the same discrete replication thresholds reappear as for a single fixed prime-power layer. The theorem does not require exact reconstruction of the offset as part of the task.

## Spend only bounded erasures to remove one arithmetic mark

Let N_p=p^(2e−1) for p^e∥m, and let T=ΣN_p. Since their LCM is divisible by m and their sum is T, the Landau asymptotic gives T≥(1/2−o(1))LU. Indeed if T grows faster than LU this is automatic, and otherwise log T≤(2+o(1))log L, while log m≤(1+o(1))sqrt(T log T). Write c_p for the number of reports divisible by N_p. The native charges in any one modulus sum to at most that modulus, so ΣN_p c_p≤S. For an allegedly optimal S=O(LU), there exists p with c_p=O(1). Delete every report carrying its full native factor. Since b→∞ this spends a vanishing fraction of the fault budget, and every further deletion now leaves a bank with v_p(LCM)<2e−1.

Euler's actual-offset collision then applies uniformly: for any fixed η>0, such a surviving LCM ≤m^(2−η) yields equal reports on two literal offsets with different p-parts in their gcd labels. The offsets are o(m) because p=m^{o(1)} and S is polylogarithmic. Therefore every further permissible deletion must retain log LCM≥(2−o(1))L. For α>0 run the replication lower bound on the remaining bank with b−O(1) deletions: large moduli can first be deleted at negligible cost, then the capped multiplicity dual prices the nameable large prime groups. For α=0 already the unpunctured survivor needs log LCM≥(2−o(1))L, so Landau alone supplies constant 2. In either case the old full-offset construction is an admissible upper bound and attains the result.

## A mixed-scale criterion without requiring all factors smooth

The same argument uses only **one** native factor. Let P₀ be any collection of subpower primes dividing m, with uniform log p=o(log m) on P₀. It suffices that (Σ_{p∈P₀}N_p)/(LU/b)→∞: some mark from P₀ then occurs in o(b) reports, and erasing them is asymptotically free. This allows other native primes to be large. The hypothesis is a sufficient criterion, not a characterization when the native charge is concentrated on large primes.

The proof keeps a single missing p on the same actual offset interval through every subsequent deletion. It does not combine local collisions on different charts or make a claim about Chan–Pak path counts.
