# The minimum order of a tournament carrying an integer triangle deficit

This supplies the exact size of the unweighted [Dirichlet-GRH triangle-deficit board](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) when only its scalar deficit must be carried. It complements the [exact conductor slices](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md). This is a compiler result, not a prime estimate.

## Exact spectrum and construction

For order n write M(n)=n(n²−1)/24 for odd n and M(n)=n(n²−4)/24 for even n. Then for EVERY n≥1 all integers in [0,M(n)] occur as M(n)−C₃(T), and none outside it occur.

For degree scores s_v and center μ=(n−1)/2, count the unique source of each transitive triangle to obtain C₃=binom(n,3)−Σ_v binom(s_v,2). Thus the deficit is half the squared deviation from μ, minus n/8 for even n and zero for odd n. Convexity (integer scores summing to nμ) gives C₃≤M(n), and the nonnegativity of a count gives the other bound.

**Paired complement collar.** Add u→v. For each old vertex w, one of u,v wins against w and the other loses, hence every old score and its mean both increase by one. If the old order is 2m+1, choose u to beat m+t old vertices, for any 0≤t≤m+1. The new opposite deviations are ±t, giving D' = D+t². If the old order is 2m, choose u to beat m+t old vertices for 0≤t≤m. The new deviations are ±(t+1/2); subtracting the new baseline variance gives D' = D+t(t+1). All old arcs are kept. On the two-row binary cross rectangle, the two rows are complements. In ±1 coordinates only their row imbalance contributes to the change of the quadratic energy.

**Intervals overlap.** If the old spectrum is the full interval, the collar gives translates of that interval by the indicated squares or pronic numbers. The largest gap between consecutive offsets is n on either parity. Also the largest offset equals M(n+2)−M(n). For odd n≥5 and even n≥6, M(n)+1≥n, so the integer intervals leave no hole. The collar is thus constructive: choose an offset such that the residual lies in the old interval and recurse. The appropriate offset is the largest allowed one not exceeding the target.

**Small orders.** Orders 1 and 2 have deficit zero; order 3 has 0 and 1. The even collar from 2 gives 0 and 2 at order 4; deficit 1 comes from a directed triangle with a universal source. The odd collar from 3 gives {0,1,2,4,5} at order 5. The even collar from 4 gives {0,1,2,3,4,6,7,8} at order 6. To obtain the sole missing cases, start transitive and reverse one arc whose endpoint scores differ by 3 at order 5 or 4 at order 6. The deficit falls by that difference minus one; this produces 3 at order 5 and 5 at order 6.

Thus the least order for D is exactly the first n with M(n)≥D, with either parity optionally prescribed. In particular N_min(D)=(24D)^(1/3)+O(1). The bounds and the construction use the actual cyclic triple count of the final board, not labels or weighted arcs.

## What this changes in the prime and gluing models

Set D(X) equal to the sum of squared rounded progression errors on the slowly growing common modulus from the linked GRH paper. The same paper establishes limsup log(1+D(X))/log X = 2Θ for the supremum Θ of real parts of Dirichlet zeros. The sharp compiler preserves the deficit exactly and turns that equivalence into

    limsup log N_min(D(X))/log X = 2Θ/3.

Therefore Dirichlet GRH is equivalent to the optimal board order being O_ε(X^(1/3+ε)) for every ε>0. Likewise the exact conductor slices can each use the least order for their own cleared-denominator energy. This improves order expense, not the estimate of the energy. The number D is computed before compression; a board need not retain signed residue data. The size is an exact scalar capacity readout, not a way to recover primes from a tournament.

There are two distinct transfer modes. Opposite-score switches retain the coordinates and their provenance; the collar compiler only retains their joint energy. Compare the [marked cokernel versus pairwise Gram trade](hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md) on the absolute-shtuka side. Even equality of an entire Gram report there does not preserve integral descent: the Fano trade keeps the Gram matrix and changes the marked binary quotient. More simply, the two marked coordinate vectors (1,0) and (0,1) have the same scalar energy but give different values under a fixed projection onto the first coordinate. Consequently the exact compressed order can be applied AFTER a conductor projection or other marked comparison, not in place of the comparison. This is the precise common limitation, not a transfer of GRH to shtukas or of a shtuka height bound to primes.

A separate [signed-count tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) appends events without rewriting old arcs. The present compiler does not assert that successive optimal boards for an arbitrary time series all embed in one another. A fixed complementary-pair extension has exactly the displayed allowable increments. The synthesis is to keep the original progression ledger for historical consistency and use this smallest readout at the requested scale.
