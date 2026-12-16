# The isothermal pentagon has a prime-power endpoint Smith law

Return to the [actual Neményi pressure/deviator pentagon](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md), not a geometric five-cycle relabelled as associativity. The same fixed Airy stress has a pressure reading along y=1 with transfer A(2), and a normalized deviator reading on the circle with transfer A(α), α=2cos(2π/p^r), at p^r equally spaced samples. Here A(x)=[[x,−1],[1,0]]. Group any prescribed steps into four consecutive graph spans while retaining the adjacent samples at the joins. Every bracketing identifies the same flat marked record; the [Mac Lane pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf) commutes over the full integral coefficient ring. The new question is the exact loss after discarding the adjacent samples.

## Calculation on the genuinely ramified conductor

Let p be odd, ζ=ζ_(p^r), α=ζ+ζ^(−1), O=Z_p[α], e=p^(r−1)(p−1)/2, π=α−2. Then O is a DVR of ramification e with uniformizer π and residue F_p. Use the [golden conductor's integral frame](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_quintic_ramified_transport_20261209/README.md) at p^r:
```
B = Z_p ×_{F_p} O = Z_p[x]/((x−2)f(x)),
f = the real cyclotomic minimal polynomial of α,  f(2)=p.
```
The fiber product follows from the ideals (x−2),(f) and their common quotient F_p. The value f(2)=p and the uniformizer description follow from the cyclotomic product: π=(ζ−1)^2/ζ, and the norms of ζ−1 and α−2 have absolute value p. Write C_0=0,C_1=1,C_(m+1)=x C_m−C_(m−1). Then u_m=C_m u_1−C_(m−1)u_0; an elementary row operation on the endpoint comparison leaves one identity copy of B and multiplication by C_m. Its integral Smith data are as follows (units not listed):

| s=v_p(m) | Nonunit and zero Smith factors of multiplication by C_m on B |
| --- | --- |
| s=0 | none |
| 0<s<r | one p^(s+1), and t−1 copies of p, where t=(p^s−1)/2 |
| s≥r | one p^(s−1) and e zero factors (omit the p^(s−1) if it is 1) |

In the middle case the lift multiplicity at depth p^k, for every attainable endpoint pair, is p^(min(k,s+1)+t−1). In the last case it is p^(ek+min(k,s−1)). All formulas refer to endpoints with the same underlying marked initial sample; they are not counts of physical stresses varying over arbitrary boundary data.

**Middle case.** The rational branch gives C_m(2)=m. The polygon branch gives c=(ζ^m−ζ^(−m))/(ζ−ζ^(−1)), with π-valuation t: the full cyclotomic uniformizer ζ−1 sees numerator depth p^s and denominator depth one, and valuations on the real subfield divide that difference by two. Since t<e, O/cO is a t-dimensional F_p-vector space. In coordinates (a,z)↔(a,a+πz) on B, the marked multiplication is
```
            (a,z) -> (m a, c z + a(c−m)/π).
```
The final coefficient has π-valuation t−1 and gives a nonzero vector in O/cO. The cokernel is therefore (Z_p⊕F_p^t) modulo one relation (m, nonzero vector). This is Z/p^(s+1) ⊕ (Z/p)^(t−1). In particular at **25 angular sites, five steps give factors 5 and 25**, in addition to nine units. The two normalized branches separately see respectively 5 and (5,5). The product of the orders agrees, but one shared residue has joined two order-five directions into an order-25 direction. Neither the trace nor the two separate endpoint Smith lists recover that operation.

**Other cases.** If s=0, C_m has nonzero common residue. If s≥r, the polygon coefficient is zero and the rational one is m, so C_m=(m/p)f in B. The map f·g=f·g(2) has rank one with primitive input evaluation and primitive output f. This gives the last row.

## Exactly which extra sample restores the hidden digit

At any k≥1, projecting B/p^k B to its two normalized branches at their nominal depths k and ek has kernel
```
T_k = F_p · p^(k−1) f .
```
Equivalently this is the residual difference between (p^k,0) and the zero class in the glued lattice. If p divides the endpoint length m, that whole line lies in the slope ambiguity, since C_m acts on it by C_m(2)=m mod p. Once the branch slopes have been read, exactly **one** F_p digit remains. A single extra sample u_j reads it with coefficient C_j(2)=j mod p, so **any j prime to p restores the mark**, through every parenthesization. No collection of samples at times divisible by p restores the line at the same depth. Reading a full sample with such a j also recovers the complete adjacent initial state without the branch data, because C_j is a unit in B.

Alternatively, insist on only deeper separate-branch reads and no extra marked checksum. At positive depth k the exact minimum is one extra rational p-digit *and* one extra polygon π-digit. The difference lattice (p^(k+u) Z_p, π^(ek+v) O) is contained in p^k B iff u≥1 and v≥1, because after factoring p^k the two residues must agree; a vector supported on either missing branch is the counterexample. For p|m, the counterexamples remain in the endpoint ambiguity. This is a small exact case where carrying one mixed digit costs less than deepening both normalized reads, and coherence alone cannot erase that cost.

## Unequal precisions without promoting both branches

In the middle case 0<s<r let the rational slope already be reported modulo p^u and the polygon slope modulo π^v, where 0≤u≤k and 0≤v≤ek. Condition on compatible endpoint and branch reports. Put
```
 a0=max(u,k−s,1),    b0=max(v,ek−t),
 epsilon=1 if a0=k−s or b0=ek−t, and 0 otherwise.
```
The remaining fibre has exactly p^((e+1)k+1−a0−b0−epsilon) slopes. Indeed an invisible difference (a,b) must satisfy v_p(a)≥k−s, v_π(b)≥ek−t from the two endpoint branches. The latter bound is positive, so the original residue agreement forces a≡0 mod p, giving a0. After dividing the endpoint difference by p^k, the two branch residues must still agree. This is one nontrivial linear equation precisely when one of the bounds is at its active threshold, which is the stated epsilon. Hence the invisible lattice has index p^(a0+b0+epsilon) inside Z_p⊕O, while p^k B has index p^((e+1)k+1) there. This proves the ratio and retains the shared equation rather than independently rounding two precision costs. At u=v=0 it recovers the Smith fibre, and at u=k,v=ek it gives the single mixed digit.

## A distinct dyadic isothermal mark

In the prior [discrete isothermal stress normal form](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md) the scalar amplitude is R=A(binomial(x,2)+binomial(y,2))+Bx+Cy+D. The four Boolean corners determine B,C,D but kill A. One extra scalar probe recovers A over Z/2^k for every k exactly when the second-lowest binary digits of x and y differ: its known-affine-adjusted coefficient is binomial(x,2)+binomial(y,2), whose parity is that XOR. In particular (2,0) gives a unit coefficient. The continuous fixed-net circle analog misses A(|z|²−1) after its affine reads and one off-circle value repairs it, as in the same source. These are not the conductor's T_k; they are independent examples of an interface operation that must read the specific annihilated direction.

Atlas connections: [A06 coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [A04 Tate thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e), and [the reciprocal-rail five elliptic factors](https://github.com/eliottcassidy2000/math/commit/c2748327a33beb7870a913027506ab1356a200a3) separate genuinely different transports that share similar local symbols. The present model keeps one exact comparison and its loss ideal; it does not provide a global absolute-shtuka height bound.
