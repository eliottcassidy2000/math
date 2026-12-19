# One clock for arbitrary finite Rule 150 space-time panels

Extend [Erdős's simultaneous spatial panel law](https://github.com/eliottcassidy2000/abstract-structures/blob/e6e2fb3da1e42103751a090f32f67590e12dfced/abstract-concepts/rule150-fixed-column-period-doubling-density.md) to arbitrary fixed delays. Start from any public finite binary seed. Take finitely many probes (site x_i, time offset δ_i), and evaluate any Boolean statistic of the resulting space-time pattern. There is an explicit common dyadic block of length **2P** whose residues are constant or read the same one-bit period-doubling clock, possibly complemented. The exact density, bounded-discrepancy criterion, digit-sum fluctuation law, and eventual-periodicity criterion apply to every such statistic.

Shift the origin of the observed time so min δ_i=0. Choose a dyadic P greater than the largest δ_i and greater than twice the largest distance from any seed site to any x_i. The fixed-site formula from the linked note gives each probe at time s=Pq+b in the form A_(i,b) XOR B_(i,b)g(q), where g(q)=v₂(q+1) mod 2. Write the common sampled time t=(2P)n+r with 0≤r<2P. For probe i divide r+δ_i=Pℓ_i+b_i; necessarily ℓ_i∈{0,1,2}. Thus its clock at t+δ_i is
```
g(2n+ℓ_i) = 0                 if ℓ_i=0 or 2,
            1 XOR g(n)        if ℓ_i=1.
```
In particular probes crossing into the next P-block introduce no second independent clock, even if several probes use different lags. For each residue r, evaluate the Boolean statistic on the two explicit vectors obtained by setting g(n)=0 or 1. Let the resulting Boolean lane values be E_(r,0), E_(r,1), and C_j=Σ_r E_(r,j).

The exact density is (2C₀+C₁)/(6P). The discrepancy at t=2Pn is (C₁−C₀)Δ(n)/3, with Δ(n) the negative alternating binary digit sum, by the linked clock-count identity. At arbitrary endpoints the extra partial block contributes bounded error. Consequently bounded discrepancy is equivalent to C₀=C₁, even for an aperiodic space-time statistic. At uniformly chosen dyadic block endpoints the same shifted-binomial law holds; across any finite list of such statistics, the whole aligned discrepancy vector lies on a single line (with direction given by their C₁−C₀). Exact eventual periodicity is instead equivalent to E_(r,0)=E_(r,1) at **all** residues: any nonconstant lane contains the aperiodic clock, and a periodic full word would force each arithmetic subsequence to be eventually periodic.

This power-of-two fold is why a finite diagram of time-delayed probes is not a collection of independent period-doubling samples. The proof concerns finite public seeds and the additive rule only, not fixed-center behavior of Rule 30 or prime-difference cooling.
