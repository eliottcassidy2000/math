# Extra wild Hasse digits over an unramified residue packet

The [full-packet prime-power law](https://github.com/eliottcassidy2000/abstract-structures/blob/27facd29f900e6c65f1f543719b06697e9406b70/abstract-concepts/witt-full-residue-packet-prime-power-hasse-digit-saving.md) gives exactly s saved digits when the residue degree f divides s. Here is an exact complementary case, and a lift-dependence example with *every pairwise valuation unchanged*.

Work in the integers of an unramified extension of Q_p with residue field q=p^f. At normalized centers u_i representing all residues, use actual centers p^v u_i and m=p^s Hasse reads per center, where 1≤s<f and v≥1. Measure the saving D from the naive largest loss v(qm−1). If the normalized roots are the Teichmüller packet, i.e. Q(X)=X^q−X, then
```
D = min(f, (m−1)v).
```
This holds also at p=2. For odd p, if (m−1)v≥s+2, the *first possible saving* s+1 for arbitrary lifts has the following exact test. Write the monic packet polynomial as Q(X)=X^q−X+pA(X), degree A<q. Then
```
D=s+1  iff  f=s+1, or  A^[m] is nonzero modulo p.
```
Here A^[m] is the order-m Hasse derivative as a polynomial. Otherwise D≥s+2. In particular at p=3,f=3,s=1,v=2 the Teichmüller packet saves three digits, but the normalized roots of X^27−X+3X^3 save two. Thus the largest Smith exponents are 157 and 158, respectively, although the 27 centers have the same residue pattern and all mutual distances have valuation two. The perturbed packet exists by Hensel's lemma at every simple residue root.

## Teichmüller proof
Use the [local reciprocal formula](https://github.com/eliottcassidy2000/abstract-structures/blob/35e3d7b6d8da4eeb12f8ad4ddf9bf33b76faf880/abstract-concepts/witt-many-center-hermite-worst-smith-precision.md). Put H_i(z)=Q(u_i+z)/(zQ'(u_i)), b_r=[z^r]H_i(z)^(-m). The saving is the minimum of (m−1−r)v+v_p(b_r) over i and 0≤r<m. For Q=X^q−X each coefficient of H_i−1 at positive order j<m has valuation at least f−v_p(j+1)≥f−s. This uses v_p(binom(q,k))=f−v_p(k) for 0<k<q, from q/k times the unit binomial of q−1. At any nonzero Teichmüller center the order m−1 coefficient has valuation exactly f−s.

Expand H_i^(-m) by powers of H_i−1. Its term using ℓ≥1 copies has valuation at least s−v_p(ℓ)+ℓ(f−s)≥f, since ℓ−1≥v_p(ℓ). At target order m−1, any term using two or more copies uses only positive constituent orders ≤m−2, whose coefficients actually have valuation at least f−s+1. Consequently all those nonlinear terms have valuation strictly greater than f, while the linear one has valuation exactly f at a nonzero center. Every positive order contributes ≥f to the precision minimum; the top order attains f, and the constant contributes (m−1)v.

## Arbitrary lifts in the first extra layer at odd p
Below order q−1, H_i≡1 mod p. The logarithmic derivative gives v_p(b_r)≥s+1−v_p(r) for 1≤r<m. For r=m−1−d>0 with d≥1, v_p(r)=v_p(d+1)<d at odd p. Hence the lower positive orders cost at least s+2 in the saving, and by assumption the constant does too. At the top order, b_(m−1)≡−m·[z^(m−1)]H_i(z) modulo p^(s+2): all terms using ℓ≥2 factors have valuation ≥s+ℓ−v_p(ℓ)≥s+2. Thus D=s+1 exactly when Q^[m]/p evaluates nonzero at some normalized residue; Q' is a unit. When f=s+1, the term binom(q,m)X^(q−m)/p has unit leading coefficient, which cannot be canceled by the lower-degree A^[m]. When f≥s+2, the entire Teichmüller term vanishes mod p and only A^[m] remains. Both degrees are <q so the polynomial test is equivalent to the evaluation test.

The result prices a scalar Hasse bank, not cross-prime gluing of shtukas.
