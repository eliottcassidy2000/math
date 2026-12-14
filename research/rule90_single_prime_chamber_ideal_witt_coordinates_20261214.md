# One-prime chamber repairs are precisely p-typical Witt-coordinate ideals

The [all-prime virtual-multiset theorem](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md) determines the divided-Frobenius closure when **every** prime acts. Here the prime p is fixed. For R=Z[x_1,...,x_r] set ψ(x_i)=x_i^p and δ(f)=(ψ(f)−f^p)/p. All conclusions also hold after localizing at p. The difference is real at odd primes: just imposing one odd Frobenius does not recover the elementary-symmetric multiset ideal.

## 1. Exact generating coordinates

For any f∈R, define the Witt vector w(f) by its ghost coordinates
```
G_j = ψ^j(f) = w_0^(p^j) + p w_1^(p^(j−1)) + ... + p^j w_j.
```
Existence and integrality follow from [Dwork's ghost criterion, as presented by Hesselholt](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf): the requisite congruence G_(j+1)≡ψ(G_j) mod p^(j+1) holds with equality. The ghost map is injective on this torsion-free ring. For a linear f=sum c_i x_i the Witt vector is literally sum c_i[x_i], including negative integer multiplicities, because the Teichmüller ghost of [x_i] is x_i^(p^j). For general f use the ghosts, not a spurious Teichmüller lift of f.

**Claim.** The least δ-stable ideal containing f is (w_j(f): j≥0). More generally for any set of chamber equations, use the sum of the ideals for those equations. This is a statement about the quotient on a *common* coefficient ring, not a construction of a simultaneous chartwise gluing.

Indeed ψ(w_j) is the jth coordinate of Witt Frobenius on w: these two vectors have the same shifted ghosts. In its universal polynomial expression F_j, the coefficient of w_(j+1) is exactly p, with no other dependence on w_(j+1): solve the jth ghost equation for F_j and note that earlier Frobenius coordinates only use w_0,...,w_j. Also F_j≡w_j^p mod p, the characteristic-p Witt Frobenius identity. Thus
```
δ(w_j) = w_(j+1) + P_j(w_0,...,w_j)
```
with integral P_j and zero constant. Starting with w_0=f, induction gives necessity. For sufficiency this recursion keeps the generators in the ideal and the divided product and sum formulas keep the entire ideal stable. The same sum argument applies to multiple equations.

## 2. Multiplicity and a sharp odd-prime counterexample

Write n=p^a m with p∤m. On reduction of the repaired ideal for nf modulo p, its first a Witt coordinates vanish. The subsequent coordinates generate exactly the p^a-th Frobenius power of the reduced ideal for f. Indeed w(nf)=n w(f) by ghosts. In characteristic p, Witt multiplication by p equals Verschiebung composed with Frobenius (it shifts coordinates one step and raises them to p), and multiplication by a unit integer m is a triangular automorphism on every finite Witt truncation, preserving the generated coordinate ideal. This proves both the delay and the special-fiber thickening without treating a repeated coefficient as a reduced sign.

At any odd prime p, take f=x+y and evaluate y=−x. Every lacunary ghost x^(p^j)+y^(p^j) vanishes, so all Witt coordinates vanish in the torsion-free quotient Z[x]. Hence the one-prime repair is exactly (x+y). The all-prime repair is (x+y,xy). In fact **even the combined closure for all odd primes** stays (x+y). At p=2, δ_2(x+y)=−xy introduces the missing equation. This is a concrete algebraic setting in which the odd sign block is genuinely invisible without the 2-place comparison; it is not a sign-choice independence assertion in the actual prime-gap triangle.

Conversely the 2-typical test is not the full multiset test either. Over Q take positive-side labels (1,2,−3) and negative-side labels (−1,−2,3). Their signed ordinary sum and every signed sum of 2^j powers vanish, but the third elementary difference is −12. These are evaluations of labeled residue coordinates, not a claimed packet of positive prime half-gaps. The example identifies the missing odd power read.

The p-typical quotient thus carries exactly the divided closure for its named prime. Tests requiring every elementary coefficient need the full family of primes or a separate mechanism recovering the missing information. For the Gilbreath program this is a warning about odd-place proofs: retaining a signed residue orbit at one place, even with all its lifted coordinates, need not retain an entire integer comparison. Compare the [sign-independent edge marker](https://github.com/eliottcassidy2000/math/blob/1d5492655c22dcc9ca3bd39cae3d20816204a978/research/gilbreath_growing_depth_sign_independent_prime_panels_20261214.md), where carrying a single nonzero residue suffices for a marker but not for a longest-run theorem.
