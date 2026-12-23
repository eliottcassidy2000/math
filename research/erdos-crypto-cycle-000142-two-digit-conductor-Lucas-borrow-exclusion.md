# 000142 — two-digit Lucas borrow exclusion for uniform arities, with a linear root budget

Cycle 209/223. Independent arithmetic. Extend the p−1/p+1 conductor threshold (141) beyond the first band. At odd prime conductor p set m=φ(n)/(p−1). Write d=pℓ+r, m=jp+k, 0≤r,k<p. If m≥p−1 then the total number of possible uniform arities is at most m−p+1, replacing the prior p(m−1) bound. Moreover for 1≤j<p a zero requires
* 1≤k≤j if r≤k;
* 1≤k≤j−1 if r>k.
In particular if k=0 or k>j there are NO uniform arities, at any depth, even if the local count is otherwise large. This excludes all m=jp with 1≤j<p.

Proof. Put J=floor((m−r)/p), D=ℓ+m−1, and a_t=binom(m,r+tp). Normalize the conductor coefficient by the nonzero B(ℓ)=binom(ℓ+m−1,m−1), then multiply by D falling J. The zero condition is exactly the polynomial
F_r(ℓ)=Σ_(t=0..J)(−1)^t a_t (ℓ)_t (D−t)_(J−t)=0,
where (x)_u is falling factorial. This has degree≤J and is not identically zero by the translate independence in 140. Hence sum over residues of possible roots is at most Σ_r J=m−p+1 (including m=p−1 where every J=0).

For m=jp+k<p² and r≤k, Lucas yields a_t≡binom(j,t)binom(k,r) mod p, J=j. For r>k there is exactly one borrow, J=j−1, v_p(a_t)=1. The factorial identity (up+w)!/p^u ≡ (−1)^u u!w! mod p for 0≤u,w<p gives
a_t/p ≡ −j binom(j−1,t) k!/[r!(p+k−r)!] mod p.
Thus after division by the common p in the latter case, the coefficients are a nonzero scalar times the binomial vector of order J in BOTH regimes.

The inclusion-exclusion identity
Σ_(t=0..J)(−1)^t binom(J,t)(ℓ)_t(D−t)_(J−t)=(m−1)_J
can be seen by choosing an ordered J-tuple from an alphabet of D names and forbidding ℓ of them. Since J<p, the constant vanishes mod p exactly when k∈{1,…,J}. This proves the claimed exclusion on the whole infinite arity axis. It is a necessary test, not sufficiency on the surviving residue classes.

## Interpretation
The quotient by common binomial factors reduces the root-search degree from m−1 to the number of base-p positions actually admitted on one lane. The single-borrow normalization matters: before dividing by p, every forbidden coefficient in the r>k region is zero modulo p and the test would say nothing. This is the exact arithmetic analogue of a named binary carry in the Gilbreath row; its information is not in an unmarked modular residue.

Roots:
* [Gilbreath two-deficient Lucas digit carry](./gilbreath-two-deficient-lucas-digits-carry-and-rigid-omissions.md): distinct carry address determines allowed realizations.
* [Gauss Witt two-jet borrow runs](./gauss-witt-two-jet-sharp-separation-borrow-runs.md): strip the actual factorial valuation before comparing.
* [Tournament first binary path Mersenne Pascal rank](../05-knowledge/results/tournament_first_binary_path_shell_mersenne_pascal_rank_20261210.md): rank from the actual triangular degree ordering.
* Weil's odd-prime two-apex Lucas carry tensor is the peer mechanism: common carry information survives despite identical marginal support.

No claim about the consecutive-prime heights or the actual Gilbreath conjecture.
