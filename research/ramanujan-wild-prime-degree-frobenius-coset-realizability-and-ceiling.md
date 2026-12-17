# Every wild Frobenius coset is realizable below the different ceiling

Use the [leading-different multiplier formula](https://github.com/eliottcassidy2000/math/blob/49f3f082ff68042a6d0a4631dd01deeb7645775b/research/heraclitus-wild-prime-degree-different-frobenius-coset.md). Fix a local base K of residue characteristic an odd prime p. For totally ramified separable degree-p fields E/K, the exact result is:

* In equal characteristic the attainable different exponents are all d≥p with d≠−1 mod p. At every such d, **every** Frobenius coset in F_p^×/μ_m occurs, where m=(p−1)/gcd(p−1,d).
* In mixed characteristic write e=v_K(p) and D=pe+p−1. The attainable exponents below D are precisely the same d with d<D, and again **every** coset occurs. At D the coset is instead **forced by the base field**. It is that of Norm_(k/F_p)(−overline{p/t^e}) modulo μ_m for any base uniformizer t. No larger exponent occurs.

In particular, fixing the different below the ceiling places no additional restriction on the unramified degree f of the normal closure beyond f | (p−1)/m. At the ceiling even the marked coset is pinned. This is a local realizability statement, not a new abelian Chebotarev estimate.

## Proof by keeping the winning derivative term

In a monic Eisenstein degree-p polynomial, every nonzero term in the derivative at a uniformizer of E has valuation p v_K(jc_j)+j−1. These are distinct modulo p, so there is exactly one winning term. For 1≤j<p, its possible valuation is pv+j−1 with v≥1. In equal characteristic the monic derivative vanishes; in mixed characteristic its valuation is D and cannot tie with a lower-degree term. This gives the necessary range.

For any allowed lower value d=pv+j−1, take the Eisenstein polynomial
  X^p + a t^v X^j − t
with a a base unit. The winning residue u=overline{F′(π)/π^d} is exactly j times the residue of a, since π^p/t reduces to 1. Thus u ranges over k^×, its finite-field norm with the minus sign ranges over F_p^×, and the multiplier formula realizes every coset. This construction works also with large base ramification.

At d=D the winning term is monic and gives
  u=overline{p/t^e} · (−overline{c_0/t})^(−e).
The norms of the variable factor are precisely the e-th powers in F_p^×, a subgroup of order (p−1)/gcd(p−1,e). Since D≡e mod p−1, that subgroup is μ_m. Varying c_0 or the base uniformizer changes the raw unit only inside the same marked coset. The ceiling is attainable by X^p−t. For this pure model, the tame quotient of the normal closure is exactly K(ζ_p): adjoining ζ_p to one p-th root splits the polynomial, the cyclotomic extension has degree prime to p, and a normal closure contains the ratios of the roots. Consequently the invariant coset and inertia order at the ceiling are precisely the cyclotomic ones (this does not claim identical wild extensions at the ceiling).

## Same highest different, two opposite local flags

For e=p−1 the ceiling is p²−1 and m=1. If K=Q_p(ζ_p), with t=ζ_p−1, the unit p/t^(p−1) reduces to −1, so the marked multiplier is +1. If K=Q_p(t) with t^(p−1)=p, it reduces to +1 and the multiplier is −1. Both bases have residue field F_p and the same absolute ramification index; at their respective ceilings the normal closures thus have unramified degrees 1 and 2. The difference is in the marked base unit, not in the discriminant exponent. Below the ceiling, even that base choice ceases to constrain the multiplier because the Eisenstein coefficient a supplies the missing unit.
