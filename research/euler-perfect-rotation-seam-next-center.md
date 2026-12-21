# A perfect-rotation seam keeps its entire center height after one ordinary Aut step

For the [perfect-core realization of a paired seam](./automorphism-tower-realize-every-paired-seam-by-finite-perfect-core.md), use odd p, T≥e≥1, m=p^e, G=G_(T,e), P=G′, x^(p^T)=z, and ρ the m-cycle of factors. Then **Z(Aut G) is cyclic of order p^T**. It is not just the smaller bank forced by the center–abelianization diagram.

## Untwist the factor transport

Write Q=SL_m(F_q), and recall the simplicity of PSL_m(F_q) for m≥3 (e.g. [Conrad, Remark 1](https://math.stanford.edu/~conrad/papers/remarkpaper.pdf#page=6)). The direct simple factors of P/Z(P) are intrinsic. Their inverse images have derived subgroups exactly the individual embedded copies Q_i (the extra preimage is central). Thus every automorphism α of P permutes the Q_i and is specified by the permutation σ and isomorphisms f_i:Q_i→Q_{σ(i)}. After identifying each copy with Q, these are automorphisms of Q with one common action on Z(Q), and conversely such an inventory defines an automorphism of P by the central product construction.

For an automorphism F of G, write F(x)=a x^u and F|P=α. The equation α ρ = Inn(a) ρ^u α on factor labels forces σ(i+1)=σ(i)+u (mod m). On the factor maps it forces successive f_i to differ by inner automorphisms of Q. Hence choose a single f representing their common outer class, and choose local inner conjugators to write
```
α = Inn(b) δ,   δ = (uniform f, affine σ),  b∈P.
```
Now δρδ⁻¹=ρ^u exactly. Therefore a=c bρ^u(b⁻¹) for some c∈Z(P). In particular
```
F(x) = c b x^u b⁻¹,
F(x)^m = x^(um),
```
since c^m=1 and x^m is central. The norm relation from the presentation reduces exactly to f(z)=z^u; it is necessary and sufficient, and no other norm residue remains. Every such F acts by u on Z(G) as well as on G_ab.

## Compute the actual center

A central automorphism of Aut(G), meaning F∈Z(Aut G), commutes with all inner automorphisms of G. Therefore F(g)g⁻¹∈Z(G) for all g; on the perfect subgroup P this forces F|P=id (the central difference is a homomorphism). The action relation then requires u≡1 mod m, since ρ has outer order m, and forces a∈Z(P). Absorb this central a into the exponent of x, using x^(p^T)=z. All the remaining candidates are exactly
```
β_v|P=id,  β_v(x)=x^v,
v∈(Z/p^(T+e))^×, v≡1 mod p^e .
```
Each exists by the presentation. Each commutes with every F: on P this is immediate, and on x, the untwisted formula F(x)=c b x^u b⁻¹ gives F(x)^v=c b x^(uv)b⁻¹ since v≡1 mod m. That is also β_v(F(x)). The parameters compose by multiplication. For odd p the group of such principal units is cyclic of exact order p^T by lifting the exponent.

The perfect-core railway thus retains a full p^T center for one genuine rung, rather than performing the designed reset. This is a positive transport calculation and a specific constraint: permuting the legs and gluing their centers realizes the static seam, but the common outer chart untwists the norm in one step. Next questions are the map from this next center into the new abelianization, and how nonuniform leg transport can evade this untwisting. No later-rung claim is made.
