# All marked Smith rectangle tails: pair of independent shores and exact tie weight

Cycle 115/223, 000100 (manifest title only; independent probability). The previous giant-row theorem now has a genuine r-row extension. It also gives a finite geometric interpretation of the earlier corank Doob eigenfunctions.

Let t=1/p, n≥r≥1, c≥0; Haar Smith partition λ padded to n rows. Condition on λ_r≥N≥1. Split its Young diagram into top r rows with N removed from each (α, padded to r), and remaining rows μ (padded to n−r). Define independent proposal ρ where α is Smith(r,r+c) and μ is Smith(n−r,n+c+r) (width c+2r). A zero rank means empty partition.

Put Q_j=∏_{i≤j}(1−t^i), w=t^{r(r+c)}, and
 A_r=Q_n Q_{n+c} Q_{c+2r}/(Q_r Q_{r+c} Q_{n−r}Q_{n+c+r}).
Then P(λ_r≥N)=A_r w^N Z_N, where Z_N=Eρ g_N and
- g_N=1 when N+α_r>μ_1;
- g_N=Q_m Q_k/Q_{m+k} when N+α_r=μ_1, m=number of top rows attaining α_r, k=number of bottom rows attaining μ_1;
- g_N=0 otherwise.
The exact conditional density relative to ρ is g_N/Z_N. The exact total variation is (1/Z_N−1)ρ{N+α_r>μ_1}; it is uniformly O_p(t^{(c+2r+1)N}), all ranks and excesses. At r=n both charts are independent trivially, A_r=1, Z_N=1. At r=1 this recovers the extreme-height theorem, and at N=1 it recovers the finite-field corank tail as a weighted seam.

Proof: the Smith exponent is Σ_i (2i−1+c)λ_i. Subtracting N from r upper rows removes precisely r(r+c)N. The lower rows acquire coefficient c+2r, while top remains c. If separated, the q-factorial multiplicity denominators split exactly, including padded zeros in α and μ. Only when the top minimum equals bottom maximum do previously distinct multiplicity blocks merge; the local q-factorial quotient is exactly g_N. The prefactors of the two Smith laws yield A_r, so each admissible λ has exactly the stated proposal weight times A_rw^N. This proves normalization and density.

For ties m,k≥1, Q_mQ_k/Q_(m+k)≤1/(1+t): fix m, ratio decreases with k because each factor (1−t^i)/(1−t^(m+i))<1, then take m=k=1. Also μ width c+2r≥2, so P(μ_1≥1)≤t^(c+2r+1)/(1−t)≤t/(1+t). Thus Z_N≥1/(1+t), and only strict separation has density greater than one. The exact TV formula follows. The 099 height tail applied to μ bounds 1−Z_N by A(n−r,c+2r)t^{(c+2r+1)N}≤t^{(c+2r+1)N}/(1−t).

## Second term for every marked order r
For n>r, write u=t^(c+2r+1), v=t^(c+2r+3), and let M be the rank of a uniform r×(r+c) matrix mod p conditional on rank at least one. Define R_m=1−(1−t)/(1−t^(m+1)).
Then
 Z_N=1−B_r u^N+O_p((uv)^N),
 B_r=A(n−r,c+2r)(1−w)/(1−wu)·[u+(1−u)E R_M].
This is uniform in n,c,r; the n=r case has zero correction.

Reason: the minimum α_r is geometric at w because all entries divisible by p^j iff α_r≥j. After dividing out its largest common p-power, the matrix is Haar conditioned to have a nonzero reduction; consequently M, the multiplicity of the minimum α_r, has the stated finite-field rank law independently of α_r. By the 099 theorem the bottom maximum tail has coefficient A(n−r,c+2r), base u and relative error O_p(v^b), including probability of multiple top ties. Conditional on α_r=j and M=m, rejection occurs on μ_1>N+j, or on equality with probability weight R_m when μ top multiplicity is one. Error from all higher multiplicities O_p((uv)^(N+j)). Average over j with geometric parameter w. This gives B_r by a finite rank-measure average. In particular r=1 M=1, recovering the previous explicit second coefficient.

## Connections
- [Type-A staircase Young diagram H=2H_mid+2n−1 and odd hooks](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): a literal rectangle removes a common rung and creates two independent shapes until the seam touches.
- [Two-axis rectangle transfer and first deformation scale](https://github.com/eliottcassidy2000/math/commit/7f3f0974813f90beefe0c4e717c024d7a1370283): width shift c+2r is the exact deformation from the removed rows.
- [Maximal trace-determinant zero rectangles and exact slice rank](https://github.com/eliottcassidy2000/math/commit/b435f2e58c7d19654046541ab360782726d50d82): boundary multiplicity determines the rank of the tied block, not just its area.
Peer Fermat's dyadic guillotine tariff and Parmenides' rank-separated geometric constraints suggest retaining the actual seam. This is a local arithmetic model, not an absolute shtuka existence proof.
