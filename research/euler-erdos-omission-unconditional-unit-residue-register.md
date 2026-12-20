# An unconditional auxiliary residue register for the omission law

The [arithmetic realization of score reversals](https://github.com/eliottcassidy2000/math/blob/88c3f19bfd76c56742ee5385b73010becc37bcb0/research/erdos-omission-arithmetic-realization-of-score-reversals.md) obtains a uniform label by conditioning that a fresh odd prime ℓ does not divide the rung n. No conditioning or denominator shift is needed if the read instead uses the ℓ-free part:
```
U_Q(n) = (n/ℓ^{v_ℓ(n)}) mod Q,      Q=ℓ^j.
```
For either lane and any fixed tuple C of valuation marks at other primes used in the cited census, the two counting terms divide equally among every unit class a:
```
# { n≤X in the incidence count : C, U_Q(n)=a }
  = # { n≤X in the incidence count : C } / φ(Q)
    + O_{Q,C}(sqrt(X) log(2X)).
```
The counts here retain slope multiplicities. In particular the unit read has zero cutoff score and is independent of the named reports through both counting terms.

Proof. Ignore the finitely many bookkeeping atoms, whose total effect is O(1). At an odd ℓ the two lanes share the multiplicative local weights 1,2,2,… at valuation 0,1,2,…. Decompose n=ℓ^k m with (m,ℓ)=1. The mark C is unchanged. The negative lane's extra dyadic factor commutes with this decomposition, since ℓ is odd. For every nonprincipal character modulo fixed Q, the cited twisted hyperbola estimate on the ℓ-free part m gives O_{Q,C}(sqrt(Y) log(2Y)) for Y=X/ℓ^k. Now sum over k with the indicated local weights. The geometric factor Σ(1 or 2)ℓ^(−k/2) is finite, so the error stays O_{Q,C}(sqrt(X) log(2X)). The principal character contribution is the unrestricted marked count since every ℓ-free part is a unit. Character orthogonality proves the formula.

Consequently fixed stochastic recodings of a valuation bit can be approximated by allocating these unit labels without discarding an ℓ-divisible fraction of the data and without changing L. The grid size φ(Q) and the arithmetic error still matter: the result preserves a finite collection of strict brackets in the affine model for sufficiently fine fixed Q, not exact crossings in the finite arithmetic counts. This is an incidence counting statement for the shared omission model.
