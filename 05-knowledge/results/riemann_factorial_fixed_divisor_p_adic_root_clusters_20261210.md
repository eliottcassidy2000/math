# Factorial-saturated port polynomials have canonical p-adic root clusters

The [p-power port theorem](slack_seminar_path_cover_p_power_full_defect_necessity.md) uses the odd central-factorial basis to force a Hamilton cycle. In fact full factorial divisibility at order (p^a) forces **all** p-adic roots, one simple root in each residue class modulo (p^a). More generally, at order (n=b p^a) with (age1) and (bge1), it forces exactly (b) roots in each depth-a class, and the normalized degree-b polynomials in the classes must themselves be factorial-saturated. This is a general polynomial result, then a constraint on literal tournaments. It does not assume a Sylow symmetry of the witness.

Call monic (Finmathbb Z_p[x]) of degree n saturated if (v_p(F(k))ge V=v_p(n!)) for every integer k (equivalently every p-adic integer). Roots are counted with multiplicity in an algebraic closure, and a root is in the class (umod p^a) when (v_p(alpha-u)ge a).

**Theorem.** For (n=b p^a), saturation is equivalent to the following two properties:

1. Exactly b roots are in each residue class (umod p^a).
2. In each such class the monic polynomial on the roots ((alpha-u)/p^a) belongs to (mathbb Z_p[x]) and is itself saturated for degree b.

For (b<p) the second valuation condition is vacuous. For b=1 both conditions amount to a simple root in each of the (p^a) classes, all in (mathbb Z_p).

## Use the translated Gauss valuation, then use the integer values again

Expand in the ordinary Newton basis (E_j(x)=x(x-1)cdots(x-j+1)):
[
 F=E_n+sum_{j<n} c_j E_j,qquad v_p(c_j)ge V-v_p(j!).
]
Indeed (c_j j!=Delta^jF(0)) is divisible by p^V. This is the elementary factorial ordering on the full integer ring, distinct from using only the unit-square port nodes in the [weighted fixed-divisor argument](shannon_chan_pak_weighted_square_fixed_divisor_20261210.md).

Fix a disk (x=u+p^h y), with (h<a), and set (V_h=sum_{ell=1}^h n/p^ell). Among the j consecutive knots of (E_j), at least (lfloor j/p^ellfloor) lie in any class modulo (p^ell). Thus its translated Gauss valuation is at least (sum_{ellle h}lfloor j/p^ellfloor) (each factor contributes the smaller of h and the valuation of its constant). It follows that
[
 v_{mathrm{Gauss}}(c_j E_j(u+p^h y))
 ge V-sum_{ell>h}lfloor j/p^ellfloor
 ge V_h+1qquad(j<n).
]
In the last step, Legendre's sum at (ell=a>h) is strictly smaller for j than for n. For the top term (E_n) the knot counts are exact and independent of u. Its Gauss valuation is (V_h), and after division by (p^{V_h}) its reduction is a nonzero scalar times
[
 (y^p-y)^{n/p^{h+1}}.
]
Only the factors whose knots are congruent to u modulo (p^h) contribute nonconstant reduced factors, and at the next digit they occupy every class equally. All lower Newton terms disappear from this chart.

Now take (h=a-1). For each reduced root (rinmathbb F_p), exactly b normalized roots belong to that open residue disk. One way to see the root count without assuming the entire normalized polynomial is monic: factor in an algebraic closure, pull the large roots out as factors (1-y/alpha) with unit reductions, and use multiplicativity of the Gauss valuation. The remaining integral roots reduce to the factors of the displayed polynomial with their multiplicities. The monic factor (G_r(y)) for each reduced residue is integral over (mathbb Z_p) and Galois invariant, hence has coefficients in (mathbb Z_p). On (y=r+pz) all other factors give units. Therefore for every integer z,
[
 v_p(G_r(r+pz))ge V-V_{a-1}=b+v_p(b!).
]
This second appeal to the value condition matters when b>1: reduction alone only places the roots at distance (v_p(y-r)>0), possibly fractional and less than 1. The monic degree-b polynomial (p^{-b}G_r(r+pz)) has all values divisible by (p^{v_p(b!)}); expressing it in the Newton basis makes every coefficient integral, since all its j-th finite differences have valuation at least (v_p(b!)ge v_p(j!)). Its roots are now integral in z. This proves both necessary assertions in the theorem.

Conversely, in (x=u+p^a z) every off-class root contributes a fixed valuation. The two properties give
[
 v_p(F(x))=V_a+v_pigl(F_u(z)igr),qquad
 V_a=sum_{ellle a}n/p^ell,
]
where (F_u) is the normalized local factor. To count (V_a), at each level (ellle a) the class containing x has exactly (n/p^ell) roots; within its final class the extra valuations are just those in (F_u(z)). This gives (V_a+v_p(b!)=V) as the lower bound on every value.

## At prime powers: exact valuation law and discriminant

For (n=p^a), let (alpha_u) be the root of residue u. Each chart (p^{-V}F(u+p^a z)) is an isometric bijection of (mathbb Z_p): divide each off-class factor by its constant valuation, leaving a unit constant plus a term divisible by p, and the remaining linear factor has unit slope. In particular
[
 v_p(F(x))=V+v_p(x-alpha_u)-a,qquad xequiv umod p^a.
]
For Haar-random x the excess (v_p(F(x))-V) is exactly geometric: its tail at integer t≥0 is (p^{-t}). Also (v_p(F'(alpha_u))=V-a) for every root, by counting other roots at each depth, so
[
                  v_p(operatorname{disc}F)=p^a(V-a).
]
This fingerprint is finer than the coefficient congruence modulo (p^a). For an odd tournament port polynomial, x=0 is always a root, so the exact linear coefficient valuation (V-a) follows at once. The full family of simple roots lives in characteristic-zero (mathbb Q_p), not only at the previous certified digit.

The two-orbit order (n=2p^a) has instead a canonical pair of roots in each depth-a disk, for p odd. The two roots of a pair need not be rational or distinct. For example products of translated and scaled irreducible p-adic quadratics in the residue classes give saturated monic polynomials in this degree, since (v_p(2!)=0). This does not assert that those products are tournament polynomials.

There is a related unit-class check at the other two-orbit order (q+1) with (q=p^a) odd. If an **even** monic polynomial of degree (q+1) is saturated, it has a simple rational root in each unit class modulo q. Its coefficient of (E_q) is (q(q+1)/2), since its x^q coefficient is zero; thus this potentially competing Newton term is divisible by (p^a). All lower terms are strictly above the translated Gauss threshold on unit disks by the same factorial deficit, while the top knots have one extra zero but no extra root in a unit class. For (a=1) reduce at depth zero and lift the nonzero simple roots. For (a>1) use unit centers at depth (a-1) as above. The deeper **nonunit** disks in that order are not claimed to be uniform.

## Exact check and context

For instance the nontrivial saturated polynomial (E_9+9E_7+81E_3+162) has 9 charts, each already tested to be an isometry at four 3-adic digits. The following 1,080 exact evaluations are a check, not the proof.

```js
const p=3n,n=9n,V=4n,base=p**V;
function f(x){let a=[1n];for(let j=0n;j<n;j++)a.push(a.at(-1)*(x-j));return a[9]+9n*a[7]+81n*a[3]+162n;}
const mod=(a,d)=>(a%d+d)%d;
let checks=0;for(let u=0n;u<n;u++)for(let t=1n;t<=4n;t++){const q=p**t,seen=new Set();
 for(let x=0n;x<q;x++){let z=f(u+n*x);if(z%base)throw Error("fixed");seen.add(mod(z/base,q).toString());checks++;}
 if(seen.size!==Number(q))throw Error("chart bijective");
}
console.log(checks);
```

Apply the theorem to (F(k)=P_k(T)), which is monic by the [Rédei–Berge expansion](https://arxiv.org/abs/2307.05569). This adds a labelled local root chart to the [literal defect-three census](riemann_tournament_full_port_divisor_fixed_defect_three_20261210.md); it is distinct from proving strong realization in the two-orbit case. Compare the project's [twenty independent graft clocks](riemann_chan_pak_twenty_prime_seed_menu_20261210.md): those charts arrange a count by varying a graft depth, whereas these charts vary the port variable of a single fixed tournament. Neither identifies crystalline Frobenius operators or constructs an absolute shtuka.
