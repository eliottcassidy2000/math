# Short-jet stability and the exact operator on common-frame errors

Extend the [sharp value-and-derivative stability theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/831cae227590ad9acfd373b795c434a8557748e4/research/hermite-near-teichmuller-bank-stability.md) and the [inverse-jet largest-slot formula](https://github.com/eliottcassidy2000/math/blob/cd706571cd7dfdcbf71dd147253a3901ada04474/research/hermite-full-teichmuller-cluster-sharp-largest-smith.md). The new input is that correlated errors in the marks can be tested with one explicit Hasse operator at each jet degree. Matching more digits point by point is sufficient but not necessary for such structured errors.

Let q=p^f, let R be the unramified DVR with residue F_q, and use marks d b_i, one for each i∈F_q, with v(d)=k≥1. Suppose b_i agrees with the named Teichmüller representative B_i modulo p^h, h≥1. For 2≤r≤p, put e=v_p(r), so e=1 only when r=p.

**Sharp uniform law.** Among all these banks with jet length r, the largest possible last Smith exponent is
```
r(q−1)k + max(0,(r−1)k−min(f,h+e)).
```
Thus a guaranteed ideal-bound read requires exactly h+e≥min(f,(r−1)k). If this fails, moving one normalized mark by p^h times a unit already attains the worst bound.

**Structured law.** Write ε(i)=(b_i−B_i)/p^h mod p as a function on the residue field, and interpolate it by its unique polynomial of degree <q. For 1≤l≤r−1 let a be the representative of l+1 modulo q−1 in {1,…,q−1}. Then in the normalized inverse jet, the degree-l coefficient change at depth h+e is precisely, up to a common unit sign,
```
(r/p^e) · D^[a] ε(i)
```
where D^[a] is the Hasse derivative. In particular, vanishing of this derivative at all named points is necessary and sufficient for the coefficient changes at that degree to gain at least one further digit. There is a real wrap at r=p=q and l=p−1: the order-p comparison on functions is an order-one Hasse derivative. This is a finite-field alias, not an assertion that derivatives of integer constants have changed.

## Proof

All normalized distances b_i−b_j are units, so the monic Hermite denominators contribute the same r(q−1)k. Let
```
W_i(b;T)=∏_{j≠i} (1+T/(b_i−b_j))^(−r).
```
In the actual scaled jet its degree-l coefficient is d^(−l)[T^l]W_i. In comparing W_i(b;T) with W_i(B;T), each underlying factor ratio before exponentiation is 1+p^h U with U integral and divisible by T. Since v_p(binom(−r,m))≥e for 1≤m≤l<p, the first-order term determines the change in each nonconstant coefficient modulo p^(h+e+1). The unperturbed W_i is 1 mod p through degree r−1: the nonzero Teichmüller branches follow from X^q−X and the coefficients of the divided polynomial stated in the largest-slot theorem; at zero the only potentially early term when q=p is killed mod p by the pth power. Expanding in the displacements therefore gives, after division by p^(h+e), the coefficient change modulo p:
```
(r/p^e)(−1)^(l−1) Σ_{j≠i} (ε(i)−ε(j))/(i−j)^(l+1).
```
This follows directly by differentiating (1+T/D)^(−r) in the difference D: the relative derivative is rT/(D(D+T)). Put s=i−j and expand the polynomial ε(i−s) by Hasse coefficients. For an exponent u, Σ_(s≠0)s^u is zero unless q−1 divides u, in which case it is −1. Thus only the Hasse order a survives, with sign (−1)^a from the expansion. This proves the structured law; the sign is uniform for that layer.

For the worst bound, all ideal normalized inverse coefficients through degree r−1 have valuation at least f; the highest has exactly f at nonzero labels by the [full-bank calculation](https://github.com/eliottcassidy2000/math/blob/cd706571cd7dfdcbf71dd147253a3901ada04474/research/hermite-full-teichmuller-cluster-sharp-largest-smith.md). The expansion just proved shows all changes have valuation at least h+e. If h+e<f, move only one label and inspect any different nonzero label: one summand remains in the linear response and is a unit after dividing out p^(h+e). It forces exact valuation h+e at the highest degree and cannot cancel with the ideal coefficient at depth f. Otherwise the ideal bank itself attains the worst bound. Substituting the coefficient valuations in the inverse-jet denominator formula gives the claim.

## Structured example and exact ranks

Take q=27, p=r=3, collision depth k=2, and h=1. An arbitrary one-digit agreement can cost an extra digit beyond the ideal worst bound: the top numerator can have valuation 2 instead of 3. If the first error lane is ε(i)=i², its third Hasse derivative is zero, so the top coefficient instead retains at least valuation 3, without a second matched mark digit. The first-degree coefficient needs only valuation 1 to retain the same overall bound, and has at least 2. Hence this nonlinear perturbation preserves the ideal worst bound. A single displaced mark does not.

At one layer, the rank of D^[a] on all q residue functions is exactly the number of 0≤m<q with binom(m,a) nonzero mod p: each surviving monomial maps to a different degree still below q. Equivalently if a has base-p digits a_j, this rank is ∏_(0≤j<f)(p−a_j), by the finite-field factorization of (1+X)^m. Thus the extra-digit condition is a linear test of known rank, not an assumption of independently perturbed errors. To identify a real Witt packet, first find the common marked coordinates and their first error lane; the calculation does not identify that packet or prove a height bound.

## Older moves used

- [Collatz 27 deck translation](https://github.com/eliottcassidy2000/math/blob/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf/05-knowledge/results/kaczynski_collatz27_odd_cycle_smith_and_elliptic_three_way_20261212.md): compare the same named residues before taking the next digit. Here it lets us interpolate ε rather than fit unrelated local errors.
- [Ternary Golay additive probe](https://github.com/eliottcassidy2000/math/blob/c275ecc75826257b8c213ef6e4a1d746eff3e265/05-knowledge/results/hadamard_ternary_golay_11_centroid_signed_stabilizer_20261212.md): the pairwise difference kernel isolates named symmetries; here summing over all difference labels selects one Hasse layer exactly.
- [Neményi joint Airy–displacement loop certificate](https://github.com/eliottcassidy2000/math/blob/a308e626f3ba7d92d26d5b11ea6955bc85192797/research/nemenyi-joint-airy-displacement-two-loop-certificate.md): test compatibility in a shared parameter frame, not merely the per-loop ranks. Here two perturbation patterns with the same raw matching depth can have different top Hasse obstructions.
