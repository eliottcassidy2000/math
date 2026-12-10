# Every codimension-four exterior coordinate can be a real Hodge obstruction

For every r≥4 there is a smooth projective complex surface S and a product of r smooth conic schemes over S whose Brauer classes are independent and whose integral codimension-four Hodge defect is

    (Z/2)^(binom(r,4)).

In particular **every** four-plane in their Brauer span has common splitting index four. This gives geometric realizability of the *maximal* exterior-code case, not just a necessary coding bound. The construction uses one placemark for each four-coordinate projection and one common surface cover. It is not a rational Hodge counterexample.

## 1. Keep many dyadic charts in one function field

Use the rank-one dyadic valuation on C and its Gauss prolongations to F=C(x,y). Pick distinct integers a_T indexed by the four-subsets T of [r], and integers c>c_0>max_{T≠U} v_2(a_T−a_U) (if there is only one chart take c>c_0>0). At the chart v_T, the variables u_T=(x−a_T)/2^c and y are Gauss units with algebraically independent residues. This is the same two-variable chart as in the [single-quartet unramification and dyadic obstruction](https://github.com/eliottcassidy2000/math/blob/a5d825c2fc7779dff92976613c683998faad7f57/05-knowledge/results/hodge_codimension_four_sharp_quaternion_counterexample_20261210.md), with x renamed u_T. Let F_T^h be its henselization.

Here is explicit approximation without losing any chart. Set z_T=(x−a_T)/2^(c_0), and e_T=(1+z_T^m)^(-1). In chart T, z_T has positive valuation, so e_T converges to 1 as m grows. In every other chart it has negative valuation, so e_T converges to 0. Consequently Σ_T e_T f_T approximates any prescribed finite list of rational functions f_T, in its respective chart, to arbitrarily high valuation. The coefficients f_T can have nonzero valuations in the other charts, as there are only finitely many; choosing m large absorbs them. This gives a direct construction of both entries of each global quaternion symbol.

For each i in [r] prescribe the following local symbols. In chart T, if i is in T give it the corresponding member of the ordered Chapman–Tignol quartet

    (u_T,y), (u_T,y+1), (y,u_T+1), (y,u_T y+1);

if i is outside T give it the symbol (1,1). Approximate both entries by global rational functions using the preceding construction. All desired entries are Gauss units, so make their ratios to the targets lie in 1+{v>2v(2)} in the relevant chart. These ratios are squares over the henselian field by Hensel, so the global symbols have exactly the prescribed local classes. In particular the complement of T is split at chart T, and the quartet at T has no zero-cycle degree with 2-valuation below two, by the previously proved dyadic obstruction over odd extensions.

## 2. One geometrically ramified cover, split at *every* chosen chart

Resolve the union of the divisors of all global entries on a projective model Z, with simple normal crossings. Enlarge to the ample normal-crossing divisor D and choose the auxiliary section s_E as in the single-quartet construction: its divisor misses the crossings of D and contains no D-component. Multiply s_E by a sufficiently high power of 2 so that v_T(s_E/s_D)≥0 at every chosen chart. Let

    L = F(sqrt(1+8 s_E/s_D)).

The same Hensel equation z²+z=2s_E/s_D has its zero-residue root at **every** chart, giving an embedding of L into each F_T^h over F. Geometrically the extension is ramified along D since the radicand has a simple pole. All symbol residues vanish after the cover. At a crossing with parameters s,t the radicand is a unit divided by st, giving st a unit square class over L; the only potentially ramified crossing symbol (s,t) can be replaced by (s,unit). Units have square residues on divisors centered at the crossing because the ground field is C. Away from crossings use ramification index two on D and the absence of original residues off D. Thus the classes are unramified on a smooth projective resolution S of the normalization. Their local readouts are unchanged. As in the single-quartet proof, purity and the degree-two model (or a rank-two twisted reflexive lattice) give smooth conic schemes with these classes.

The classes on S are independent. For a nonzero proposed linear relation, take a chart T containing an index with nonzero coefficient. Restriction kills indices outside T and leaves a nonempty combination of the independent local quartet. The quartet is independent: if one were dependent, three or fewer of its classes would generate it, and three quaternions are jointly split by a quadratic over the global complex surface field. More directly, for the specific quartet over F its four restricted classes at F_T^h are independent by the same argument applied to the unramified single-quartet global model and then, if needed, by global triple linkage on that model: a local relation could leave only three specified generators, and a quadratic splitting those three over a complex surface field extends to a quadratic or a split algebra at the chart. Either alternative contradicts the local obstruction. Thus no relation survives.

## 3. Each chart reads one exterior coordinate

Write x_U for the squarefree fiber monomial indexed by U. The independent-basis derivative and the algebraic zero-fiber kernel from the seminar identify the Hodge defect in degree four with the quotient of the even coefficient lattice in these coordinates by the cycle image. At chart T there exist rational points on the complement factors. For an algebraic codimension-four class on the global product, extend to F_T^h and pull back along the inclusion of the four-factor subproduct obtained by fixing those complement points. This is a refined pullback on smooth varieties. Its zero-cycle degree is the coefficient of x_T: all other fiber monomials vanish when the complement coordinates are set to zero. The dyadic quartet forces that degree to be divisible by four. Since there is a chart for every T, each algebraic coordinate is divisible by four independently.

Conversely each 4x_T is algebraic: over L split three of its four classes by a quadratic using triple linkage over complex surface fields, then split the fourth by an extension of degree at most two. Transfer a point from a total degree-four splitting algebra (repeat the cycle if necessary), close the resulting zero cycle over the surface and pull back to the full product. Hence the algebraic fiber lattice is **exactly** 4Z in every coordinate, while the Hodge lattice is 2Z. This proves the claimed maximal elementary dyadic defect.

Finally, the [basis-free exterior comparison](https://github.com/eliottcassidy2000/math/commit/2f69876ce0c2b5bc9591f47f1320c09ade34ca51) is between vector spaces of equal dimension and therefore has zero kernel here. If any four-plane had index two, its nonzero wedge would lie in that kernel. Thus the entire Grassmannian is geometrically flagged by index four, including four-planes not visible as coordinate subproducts in the chosen presentation.
