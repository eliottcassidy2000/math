# Deterministic doubled Smith rectangles versus random single-row condensation

Ordered session 181/223; pinned crypto-notes manifest directory 000140 (manifest only). Independent arithmetic/probability comparison connecting 115's deterministic doubled Smith theorem to peers Gauss/Fermat's exact conditional Haar Smith condensation.

For a partition λ of total p-adic mass N, the conditional infinite-rank Haar Smith law at any fixed rectangular excess has
P(λ | mass N)=Q_N p^N/|Aut(G_λ)|,
Q_j=∏_{i=1}^j(1-p^-i),
|Aut(G_λ)|=p^(Σ (λ'_i)^2) ∏_a Q_(m_a(λ)).
(The common width factor cancels; this is the peer's conditional law.) Thus the exact log-p tariff relative to a cyclic single row depends on the squared column heights, not just the determinant mass. The cited conditional law is standard finite-abelian Smith distribution; the following deterministic comparison is independent.

## DRT tower: exact extreme rarity
For the h-times doubled dyadic DRT starting at order7, let n_h=2^(h+3)-1. At any odd prime p|n_h, put e=v_p(n_h), r=n_{h-1}-1. The deterministic signed-skew torsion p-part is precisely rectangle λ=(e repeated r), from 115. At mass N=e r its exact conditional Haar probability is
P(rectangle | N)= (Q_N/Q_r) p^(-e r(r-1)).
This follows since λ'_i=r for i<=e and its sole positive multiplicity equals r. The factor Q_N/Q_r is at most1 and tends1 when r grows, uniformly in e>=1. Thus every such rung is exponentially rarer in the square of its row count, even after conditioning on exactly the large determinant.

Every odd prime occurs along infinitely many dyadic rungs: p|n_h iff ord_p(2) divides h+3. If p appears at valuation e0=v_p(2^d-1), d=ord_p(2), then e=e0+v_p((h+3)/d) by elementary lifting of valuations. So r grows exponentially whereas e changes only logarithmically along that progression. The deterministic model distributes determinant height over exponentially many equal factors; the random conditional model condenses it into one long row with bounded remainder. They are not interchangeable notions of typicality.

## General seed lower tariff
At any h>=2, the seed-dependent block group in 115 repeats b=2^(h-1) times, with h-dependent local partition μ. All nonzero column heights are at least b−2 for h>=3, because an active scalar lane contributes b−2 and an active seed lane contributes b. Therefore Σ(λ'_i)^2 ≥ (b−2)N. Thus conditional probability is at most
Q_N / ∏_a Q_(m_a) · p^(-(b-3)N).
The prefactor can be bounded by Q_∞^(-number of distinct parts), subexponential relative to this large deterministic replication tariff. The rectangular DRT formula above is exact and stronger.

Three roots: Smith Ferrers total-mass versus boundary-height condensation (Gauss/Fermat), dyadic tournament Gram integral doubling, and Mersenne prime-divisibility clocks (including 27/127 local marks). This quantifies how severe a misspecified independent-chart assumption can be while keeping total determinant fixed. It does not claim deterministic tournament torsion is sampled from the Haar law or construct a global shtuka.
