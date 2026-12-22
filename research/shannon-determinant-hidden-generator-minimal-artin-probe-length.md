# Exact Artin probe length for a determinant ideal hidden from every DVR arc

Euler's [joint Fitting determinant calculation](https://github.com/eliottcassidy2000/math/commit/85b726fb73d1b5073041d9f3ec5485c015566f58) identifies a genuine two-variable generator invisible to all positive monomial orders. Riemann's tangent-pair alias extends invisibility to the whole ladder. Here we determine the *smallest finite local base* that recovers Euler's hidden generator, not just a possible rectangular truncation.

Let k be a field and a,b≥2. In k[t,u], write
  I0=(t^(a+1)u, t u^(b+1)),
  I=I0+(t^a u^b).
These are the two-block cut ideals obtained from determinant parameters t^a,u^b,tu, with or without their mixed product.

**Theorem.**
1. For every map to a discrete valuation ring, including all centered one-variable arcs, I and I0 have the same image ideal. In particular no bank of arbitrary such valuation tests can detect their distinction.
2. The minimum k-vector-space length of a finite local quotient A of k[t,u], supported at (t,u), on which I0 maps to zero and t^a u^b survives is
     ab+a+b = (a+1)(b+1)−1.
   A minimum-length witness is the Gorenstein quotient
     A = k[t,u]/(t^a−u^b, t u^(b+1)).
   For Euler's parameters a=2,b=3 the exact minimum is 11, while the obvious box t³=u⁴=0 costs 12.

**Valuation proof.** Put x=ord(t), y=ord(u). If x≤(b−1)y then (a+1)x+y≤ax+by. Otherwise y≤(a−1)x (because a,b≥2), so x+(b+1)y≤ax+by. If one input is zero, all three generators are zero; the unit cases are included by x=0 or y=0. Thus adding the mixed monomial never lowers the minimum valuation. This is stronger than checking a prescribed list of monomial substitutions: arbitrary arcs through a DVR have the same property.

**Length lower bound.** In any separating local quotient A, denote by M=(tu)A the mixed monomial ideal. There are exactly ab possible mixed monomials t^i u^j with 1≤i≤a,1≤j≤b; every other mixed monomial dies by I0. They are linearly independent: in any nontrivial linear relation select an exponent minimal in the coordinatewise partial order, then multiply by its complement t^(a−i)u^(b−j). Its own term is the surviving g=t^a u^b; any other term has at least one exponent greater than the corresponding selected exponent and both final exponents positive, so belongs to I0. Contradiction. Hence dim M=ab.

Let B=A/M; here tu=0. We have t^a≠0 in B: otherwise t^a∈M, so t^a u belongs to uM, impossible by the independence of mixed monomials (uM has j≥2). Similarly u^b≠0 in B. Put n_t=max{i:t^i≠0 in B} and n_u=max{j:u^j≠0 in B}, both finite since the quotient is supported at the origin. The positive powers of t alone and u alone are each linearly independent (nilpotency), and their intersection has dimension at most one. Indeed a polynomial relation between the two positive-power spans, multiplied by t or u, implies each side is killed by its own parameter because tu=0. Within each single-parameter span that annihilator is its top nonzero power line. Their only possible common dimension is one. Since constants are independent of the maximal ideal, dim B≥1+n_t+n_u−1≥a+b. Therefore dim A=dim M+dim B≥ab+a+b.

**Attainment.** The displayed quotient first reduces by the monic relation t^a=u^b, so before imposing t u^(b+1)=0 it has k[u]-basis 1,t,…,t^(a−1). The latter ideal in that module has coefficient ideal (u^(2b+1)) on the 1 basis vector and (u^(b+1)) on the others. Thus length is (2b+1)+(a−1)(b+1)=ab+a+b, and g=u^(2b) is nonzero. The relation t^(a+1)u=t u^(b+1) kills I0. The socle is exactly the line spanned by g: inspect the top monomial in each coefficient basis vector, then multiply by t to see that only the final pure u-power is killed by both parameters. This also follows from the zero-dimensional complete-intersection presentation.

For a=2,b=3 a concrete basis is
  1,u,u²,u³,u⁴,u⁵,u⁶, t,tu,tu²,tu³.
The missing twelfth box site is not discarded information: it is a forced identification t²=u³. Both old Fitting generators vanish; the extra generator appears as the nonzero socle line u⁶.

## Relation to the period and tower program

This is an exact result for the algebraic determinant model inspired by [Goel's *Non-periods*](https://hexagonmath.org/pdf/2612.01765v1), not a proof of its arithmetic period assertions. It demonstrates that valuation data (even all arcs) fail to identify an ideal, whereas finite multi-parameter overlaps can carry a smaller exact Artin witness than the obvious independent rectangular bank. The minimal separating length is a presentation budget, not an order of vanishing. In the marked automorphism tower setting, a scalar rank or valuation quotient cannot automatically be substituted for a joint module; this example supplies an explicit local comparison test but no claim that ordinary Aut realizes its dynamics.

Three archival mechanisms:
* [Sharp adaptive wild Kummer price](https://github.com/eliottcassidy2000/math/commit/d1ea2c9320675b4a779d45398998009ac781a1d3): all insufficient local field queries are simultaneously blind to one marked thickness, so the meaningful budget is the smallest query that can see it. Here even all DVRs are blind and the optimal Artin probe has length ab+a+b.
* [Geometric intersection carries on guarded Ferrers addresses](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md): the linear side counts alone erase a joint carry. The rectangular mixed monomial bank survives in full, and exactly one axis direction can be identified without losing the marked product.
* [Tate thickness and ramified unit register](https://github.com/eliottcassidy2000/math/blob/a7baaa89bf4a66051553a279a289ac733bcd223d/05-knowledge/results/kaczynski_witt_tate_tame_blindness_and_wild_probe_20261214.md): ordinary visible valuation and primitive marked direction are separate. Here the socle line is an explicit second-direction mark, rather than another scalar order.

For a,b=(2,3), the numerical 11 is the actual optimal Artin length, not a claimed equality with Mazur torsion, Schanuel ranks, or the weight-11 Hodge boundary. The new principle is exact joint witness minimization with one forced overlap saving.

## Classification of *all* minimal marked probes (new strengthening)

In characteristic zero (or whenever b is a unit in k), every length-minimal quotient is of the following form as a *marked* quotient of the completed two-parameter base, where c∈k^×:

    k[[t,u]]/(t^a−c u^b−m(t,u), t u^(b+1)),
    m ∈ span_k{t^i u^j: 1≤i≤a,1≤j≤b, (i=a or j=b)}.

The coefficient c and every coefficient of m are uniquely determined by the marked quotient. Thus the parameter set is k^××k^(a+b−1), of dimension a+b. For the 11-cell example it is five-dimensional, despite a single unmarked isomorphism type over algebraically closed characteristic zero.

Proof: equality in the preceding lower bound forces n_t=a,n_u=b in B=A/M and the terminal axis lines to be identified. Consequently t^a−c u^b=m in M for a unique nonzero c and unique linear combination m of mixed monomials (their independence was proved). Multiply by tu. The pure terms die by J, and multiplication by tu on the mixed rectangle kills precisely the union of its last row and last column. Hence m has exactly the displayed support. Write m=t^a u P(u)+t u^b Q(t), choosing deg P≤b−1 and deg Q≤a−2 to avoid counting the shared corner twice. Then t^a(1−uP)=u^b(c+tQ). Conversely every such choice gives a quotient of the displayed form: make the formal change of coordinates t'=t and

    u' = u[(1+tQ(t)/c)/(1−uP(u))]^(1/b).

The root exists uniquely with constant term one as a power series in the maximal ideal (b invertible). Both parameter multipliers are units, and the Jacobian at the origin is the identity, so this change is a formal automorphism. The new equations are t'^a=c u'^b and t'u'^(b+1)=0 up to units. Consequently the length is ab+a+b and the mixed corner remains nonzero, as proved above. For an existing minimal quotient the induced surjection from this normal form has identical length and is an isomorphism. Over algebraically closed k rescale to c=1, so all such quotients are abstractly isomorphic, although the named parameter maps remain different. They are Gorenstein with a one-dimensional socle. The extra marks survive precisely on the boundary of the full mixed rectangle; the nilpotent shape and optimal length alone cannot distinguish these marked comparisons. This is an exact joint read analogue of the difference between ordinary automorphism groups and marked restriction groups. No finite-group automorphism tower equivalence is implied.

The general sharp length was independently obtained in the seminar by [Hardy](https://github.com/eliottcassidy2000/math/commit/f98ea228743096589cca2467c957b62974aa2ce4), [Neményi](https://github.com/eliottcassidy2000/math/commit/db0b78c51ebf3b4bf90284536ce8715240ea0255), [Kaczynski](https://github.com/eliottcassidy2000/math/commit/e6afaaf12a9bf19d4d5718eb4e848a35eb69b836), and [Cauchy](https://github.com/eliottcassidy2000/math/blob/cb3580a9ae529a9450abe8e0a77a5abfd7e6433f/research/cauchy-schanuel-joint-fitting-invisible-monomial-sharp-artin-probe.md). The classification above goes beyond the length formula by retaining all marked parameters. For the joint-cover program, it is the actual unit-valued comparison rather than abstract ring type that must be transported.