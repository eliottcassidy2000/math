# Reversibility forbids the Markov cooling-order reversal

[Hadamard's joint Markov example](https://github.com/eliottcassidy2000/math/blob/2d9145d132c0ed7a536dcfe5b67699688c5bd701/research/hadamard-gilbreath-joint-markov-cooling-order-reversal.md) shows that a power-of-two Gilbreath control depth can retain more ceiling cells than the preceding depth when run boundaries and labels are coupled. The reversal is impossible for a **reversible** three-state generator, even when those boundaries and labels are correlated. Equal entrance and exit distributions suffice, and there is an exact criterion for how much imbalance is needed to reverse the ordering. Equality can occur with nonfair interior labels.

## A symmetric register for two different ends

Keep T,u,v,ρ,r,l,C,R from the joint model. Put P=diag(r)^(−1) T diag(r)/ρ, the two-state stochastic chain conditioned on an extended endpoint run. Its stationary law is π_i=l_i r_i. The entrance and exit laws are α_i=u_i r_i/(u r) and β_i=l_i v_i/(l v). Define

    S = diag(π)(P⊙P)diag(π)^(−1),    A = I−ρS.

Every two-state stochastic chain is reversible in its own stationary law. Thus S is symmetric: writing a=P_01,b=P_10, the off-diagonal entries of S both equal ab and the two diagonal entries are (1−a)² and (1−b)². A is positive definite by similarity to I−ρ(P⊙P), since the positive substochastic matrix P⊙P has spectral radius below one. Substitution in the joint formula gives

    R/C = αᵀ A^(−1) β.

This correctly compares words read in the same temporal order. It does not assume that the exit word is distributed as the entrance word just because the full chain is reversible.

Put m=(α+β)/2, d=(α−β)/2, D=1ᵀA1=2−ρ[1+(1−a−b)²], and m₀=A1/D. Symmetry cancels the mixed terms, while 1ᵀ(m−m₀)=0, giving the exact split

    R/C − 1/(2−ρ)
       = ρ(1−a−b)²/[D(2−ρ)]
         + ||m−m₀||²_(A^(−1)) − ||d||²_(A^(−1)).

The power-of-two depth retains *more* ceiling than the preceding-depth sequence precisely when this expression is negative. This follows from the earlier limits by comparing safe weights R and (C+ρR)/2. Thus the antisymmetric entrance/exit mismatch must beat the two nonnegative costs here; one-site fairness alone is not the right criterion.

## Reversibility and a nonfair equality example

Detailed balance for the full three-state generator, with stationary weights ω, gives u_i proportional to ω_i v_i and l_i proportional to ω_i r_i. Consequently α=β and d=0. The power-of-two depth then cools at least as fast. Equality holds exactly when P has identical rows π (equivalently a+b=1) and α=β=(1−ρπ)/(2−ρ), entrywise.

For example, in order 0,H,* take the strictly positive matrix

    [ 3/8    15/56   5/14 ]
    [ 7/40   1/8     7/10 ]
    [ 1/8    3/8     1/2  ].

It is reversible with unnormalized weights (49,75,140): each stationary edge flux equals its reverse. Its endpoint Perron root is 1/2, the conditioned endpoint law is iid (3/4,1/4), and the two boundary laws are both (5/12,7/12). These equal (1−ρπ)/(2−ρ); the two limits coincide despite the biased endpoint labels. Conversely if α=β and the conditioned chain has genuine internal Markov dependence (a+b≠1), the difference is strictly positive without any further assumption about where the gates occur.

Archive lenses: [marked common witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) separate a shared law from a matched label; [Pell reciprocal rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) retain the normalization across reflection; [three-point Gram tests](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivate keeping the signed joint quadratic form instead of marginal frequencies. This is an exact statement for the random-tape control model only, not about prime gaps.
