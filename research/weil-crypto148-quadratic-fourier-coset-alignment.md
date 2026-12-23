# Exact coset-compressed Fourier alignment of quadratic signs (directory 148)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000148-forrelation-not-in-ac0p/README.md) motivates Fourier correlation. This note concerns a concrete deterministic quadratic sign and a restricted correlation optimization; no quantum oracle or AC0[p] theorem is verified.

Let f(x)=(-1)^q(x) on F₂^m for a Boolean quadratic q, with alternating polar matrix P of rank r. Let R=ker P and U=R^⊥=im P. With Walsh transform normalized by 2^(−m), the Fourier support is an affine coset S=s+U, all nonzero coefficients of magnitude 2^(−r/2). Their signs form a quadratic phase on S whose polar form ω on U is nondegenerate, with
                   ω(Pu,Pv)=u^T P v.
This is well-defined modulo R. For completeness, shifting x by h∈R multiplies f(x) by the constant sign q(h)+q(0), so nonzero coefficients obey the corresponding affine orthogonality condition. Squaring and summing over shifts gives magnitude 2^(−r/2). Translating a frequency by Ph translates the original sum by h, from which the phase difference is affine with polar ω.

For a linear subspace W≤F₂^m, constrain the second sign vector g to be constant on W-cosets. Define normalized correlation
                  Φ(f,g)=2^(−m/2) Σ_a f̂(a)g(a).
This equals the ordinary Euclidean correlation of f with the normalized Hadamard transform of g, divided by 2^m.

**Theorem.** Put K=U∩W, k=dim K, ρ=rank(ω|K). Then
             max_{g constant on W-cosets} Φ(f,g)
                      = 2^((r−m)/2 − k + ρ/2).
Without the constraint the maximum is 2^((r−m)/2). Thus the exact retained fraction is 2^(−k+ρ/2): compression dimension alone is insufficient; the symplectic restriction matters.

Proof: optimize g independently on each W-coset by taking the sign of the sum of Fourier coefficients there. Intersecting S, these cosets partition S into precisely the affine K-cosets. On a K-coset the quadratic phase sum is either zero or has magnitude 2^(k−ρ/2), by the same radical shift calculation used for the Walsh transform. Its nonvanishing requires matching a fixed linear character on H=rad(ω|K) of dimension k−ρ. When the coset varies over U/K, the induced characters on H are uniformly distributed: ω is nondegenerate on U, and H is orthogonal to K, so the map U/K→H* is onto. Exactly a fraction 2^(−(k−ρ)) of K-cosets survive. There are 2^(r−k) cosets, hence sum of absolute phase sums is 2^(r−k+ρ/2). Multiply by coefficient magnitude 2^(−r/2) and outer factor 2^(−m/2). This proves exactness and specifies an attaining g.

At fixed k, isotropic restrictions have ρ=0 and lose 2^−k; nondegenerate restrictions have ρ=k and lose 2^−k/2. The latter is possible only at even k. A full-support compression K=U retains 2^−r/2, while W transverse to the Fourier support's direction loses nothing.

## Tournament specialization: sharp odd/even cut-cycle contrast

Take f=(-1)^{number of cyclic triangles of the tournament mod2} on the m=C(n,2) independent named arc reversals. Its polar matrix is P=B^T B for the binary graph incidence map B on K_n (the triangle parity quadratic coefficients are precisely adjacent arc pairs). As proved in the archival scalar AND tariff, rank r=n−1 for odd n, n−2 for even n. Let W=ker B, the cycle space; the constraint on g amounts to reading only its named vertex degree parity when its frequency address changes.

If n is odd, L=BB^T=I+J over F₂ acts as identity on the even-sum space E=im B. The support direction is U=B^T E and has zero intersection with W. Thus imposing cycle-constant g loses NOTHING: the maximal correlation remains 2^((n−1−m)/2).

If n is even, L=J kills E. Then U=B^T E⊂W, of dimension n−2, and the symplectic form on U is nondegenerate. Consequently k=ρ=r, and the constraint reduces the maximum to exactly 2^(−m/2), a factor 2^−((n−2)/2) below unrestricted. For n=5, m=10, the value remains 1/8; for n=4 it drops from 1/4 to 1/8; for n=6 it drops from 2^−(11/2) to 2^−(15/2). These are ordinary alignment budgets, not statements of distinguishability in a complexity class.

The even/odd split comes from the cycle/cut intersection, not a generic parity heuristic. In particular even n can retain its ordinary scalar rank while losing all the fine Fourier-phase benefit under a degree-parity-only second vector.

Independent control: in dimensions m=1,...,8, all possible even quadratic ranks r≤m, 24 deterministic choices of linear term and linear-subspace generators per (m,r) in canonical symplectic coordinates. Direct integer Walsh transforms and coset coefficient-sum optimization agree in all 576 instances. The proof handles arbitrary P, affine Fourier shift, and W.

## Archive joins

- [Triangle-parity spectral cut read packing](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md): the spectral support and its magnitude already follow from quadratic radical shifts. The new formula accounts for phase cancellation when the frequency vector is forced constant on a linear quotient; support size alone no longer suffices.
- [Tournament cut Fourier modes and commuting squares](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/05-knowledge/results/tournament_cut_fourier_squares_20261020/FOURIER_MODES_AND_COMMUTING_SQUARES.md): competing cut gauges retain different Fourier information. Here the retained fraction is controlled by the symplectic rank of their intersection with the spectral direction.
- [Rule90 elementary Pfaffian normal form](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/ramanujan_rule90_elementary_pfaffian_normal_form_rank_two_all_ranks.md): quadratic rank strata distinguish parity carriers. Our formula prices each rank stratum quantitatively for this exact correlation observable, not Rule90's central-column behavior.
- Peer [theta-braid Fourier radius](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/hardy-crypto-208-theta-braid-fourier-radius.md) distinguishes pinned free-arc shapes using Fourier behavior. Here the quotient W is explicit and the exact phase-retention loss distinguishes even and odd complete graphs without assuming any nonlinear pinned distribution.

Nothing here proves the general Forrelation circuit lower bound or polynomial hierarchy noncollapse.
