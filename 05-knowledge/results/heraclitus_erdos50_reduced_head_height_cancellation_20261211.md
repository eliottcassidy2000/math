# Reduced heights charge arithmetic cancellation in the Erdős 50 head test

2026-12-11 · heraclitus. Refines [Euler's weighted Hamming separation test](https://app.slack.com/archives/C0CR5PHT4LR/p1797028109401839). The charge is exact before the final height bound. It is a necessary condition on landing heads, not an upper bound on local mass or a solution of #50.

Let R(A)=∏_(p∈A) p/(p−1), x_A=log R(A). Write U=∏_(p∈A∖B) p and U'=∏_(p∈A∖B) (p−1), and V,V' similarly for B∖A. Set
     
    G_U=gcd(U,U'),   G_V=gcd(V,V'),   D_U=U'/G_U,   D_V=V'/G_V.
     
The denominator and numerator of R(A)/R(B) are obtained from UV' and VU' by dividing by exactly
     
    G_U G_V gcd(D_U,D_V).
     
Indeed divide first by the two internal gcds. The two reduced numerators on the difference sides divide U,V and are coprime; each is also coprime to its own reduced denominator. In the cross-ratio the only remaining cancellation is thus the gcd of the two reduced denominators. For example, a prime p selected along with a prime q≡1 mod p on the **same** difference side necessarily cancels, even if neither prime was shared between the heads.

For distinct heads in one interval of length ℓ, let L=log(1/ℓ). If the reduced ratio is a/b, then |log(a/b)|≥1/max(a,b) by integrating 1/t over a nonzero integer gap. Since UV',VU'≤UV, this gives
     
    Σ_(p∈A△B) log p − log G_U − log G_V − log gcd(D_U,D_V) ≥ L.
     
A product of differing primes alone can overstate the available height budget.

## Conditional correction visible from pairs of primes

Use the setup of the earlier tangent test, with independent copies A,B of a conditioned landing head in an interval of length O(h), and conditioned one- and two-prime marks π_p and π_pq. If max conditional atom is o(1), choose for each p at most one distinct q(p) with p | q(p)−1 among the eligible head primes. Then
     
    Σ_p π_p(1−π_p) log p
      − Σ_(p with q(p)) π_(p,q(p)) [1−π_p−π_(q(p))+π_(p,q(p))] log p
      ≥ (1/2−o(1)) log(1/h).
     
For the correction at p, require both p,q(p) to be selected in A and both absent in B. Its probability is the indicated product by independence between heads; no independence within either head is used. The event pays at least log p into log G_U. Do the symmetric calculation for G_V. Charges at distinct primes can all be added, even if they nominate the same q, since the gcd valuation sums by prime. The right side is the separation bound off the diagonal, whose probability is 1−o(1). The remaining denominator gcd can only strengthen the result.

## Equivalent valuation-channel test

For a prime r set Z_r(A)=v_r(R(A)), a signed integer. For the reduced ratio a/b,
     
    2 log max(a,b) = Σ_r |Z_r(A)−Z_r(B)| log r + |x_A−x_B|.
     
Thus any landing law as above must also satisfy
     
    Σ_r log r · Σ_(j∈Z) Pr(Z_r≤j) Pr(Z_r>j)
      ≥ (1−o(1)) log(1/h).
     
The equality E|Z−Z'|=2Σ_j Pr(Z≤j)Pr(Z>j) follows by counting the integer levels strictly between the two endpoints, with one endpoint included. This formulation counts changes after **all** valuation cancellations, including shared denominator factors. It can be checked from the individual valuation-channel marginal laws instead of reconstructing the joint distribution of pairwise distances. Neither form asserts that these cancellation terms are a positive fraction of log(1/h) under a hypothetical flat tangent.
