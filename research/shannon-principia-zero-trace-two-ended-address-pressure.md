# Two-ended address pressure for Principia's 81/64 subsystem

Read-only source: [Principia's research notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), result 2. Take F(x)=(81x+d)/64 where d=0,+1,−1 on residues 0,15,49 mod 64. This is the partial zero-trace subsystem, not full Collatz.

For two length-L paths from x,y let their digits be d_i,e_i, 0≤i<L. At λ=81/64, subtraction gives the joint height identity

    64^L (y_L−x_L)=81^L (y−x)+Σ_i (e_i−d_i)81^(L−1−i)64^i.

If a,b are the first and last mismatch, then v₂(y−x)=6a+v₂(e_a−d_a) and v₃(y_L−x_L)=4(L−1−b). At each prime the indicated term is the unique term of lowest valuation on its side of the identity. In particular an opposite-sign mismatch has one extra dyadic bit compared with an active-versus-zero mismatch. Complete word agreement on distinct starts gives divisibility of the input gap by 64^L and of the output gap by 81^L.

The real residual satisfies |(y_L−x_L)−λ^L(y−x)|≤(2/17)(λ^L−1). Thus first-a and last-s agreement imply both |y−x|≥64^a and |y−x|≥81^s/λ^L−(2/17)(1−λ^(−L)). These two guards run on the same pair of heights, not independent phase averages. This combines a signed multiplication-table receipt, the Gilbreath Young-boundary distinction between first hits and shared traces, and the nine-clock distinction between a coarse shore and a named partner.

## Orbit complexity, not phase complexity

A hypothetical infinite positive integer subsystem orbit is strictly increasing, since 17x+d>0 for x≥1. Its height obeys x_t≤λ^t(x_0+1/17)−1/17. For all t with λ^t(x_0+1/17)≤64^L the start is strictly below 64^L. Distinct starts in that range must give different length-L words by the full-agreement divisibility. Therefore its number of distinct signed length-L blocks is at least

    1 + floor(log(64^L/(x_0+1/17))/log λ)

when positive. The lower slope is log(64)/log(81/64)=17.6548475770… . It excludes Sturmian and other low-linear-complexity words as actual integer survivors, not all zero-entropy words. The argument counts along one pinned orbit, not across phases.

## Repeated packet receipt

For a length-p packet write its map as (81^p x+D)/64^p and A=81^p−64^p, so |D|≤A/17. For q consecutive copies starting at positive x, the integer A x+D is positive and must be divisible by 64^(pq), because A x_(pq)+D=(81/64)^(pq)(A x+D). Thus

    x ≥ 64^(pq)/(81^p−64^p) − 1/17.

The signed translation is retained, not just the slope. There is no general residence bound or synchronization with full Collatz here.
