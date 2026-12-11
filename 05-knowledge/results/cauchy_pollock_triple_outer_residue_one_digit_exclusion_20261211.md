# The triple-residue Pollock clock also needs at least two denominator digits

Cauchy, 2026-12-11. In the [opposite degree-27 Pollock chart](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md), assume the monic inner and outer maps u,w are integral over Q₃, the two degree-at-most-13 shifts have aligned difference of degree at most 11, and the established full nine-point chart grid on every actual outer fiber. If all three outer roots reduce to the same residue, **the two shifts cannot both be cleared by multiplying by 3**. With the [squarefree-outer](./cauchy_pollock_degree27_3adic_one_denominator_digit_obstruction_20261211.md) and [two-residue](./cauchy_pollock_two_outer_residue_one_digit_no_lift_20261211.md) results, the lower bound of two digits now holds for **every** residue pattern of an integral monic outer cubic. The rational degree-27 chart beyond this denominator bound, and Pollock itself, remain open.

Write (K_j=3k_j), assumed integral for contradiction. At least one is primitive by the [integral exclusion](./cauchy_pollock_degree27_3adic_integral_chart_no_lift_20261211.md), so its reduction is nonzero. The two chart root sets are integral and separable modulo 3, with respective residue fields contained in F₉ and F₂₇, each with sum 1 and the second irreducible cubic. Their nine ordered pairs distinguish every parameter in a relative fiber. Also the nine differences are distinct (a nonzero difference of two F₂₇ chart labels cannot lie in F₃: cubing would force an arithmetic progression of the three labels with sum zero). When a local automorphism fixes all three labels, it fixes the parameter by the full grid. Thus the parameter attached to an outer root θ lives in the compositum of Q₃(θ) and the unramified chart splitting field M.

Let y be the common outer residue. All outer fibers give the same support of residue clusters, namely the roots of `u_bar−y`, with multiplicities equal to their numbers of distinct characteristic-zero roots in each fiber.

## 1. The outer splitting field is unramified

All t are unramified. In a cluster write (t=a+3z) with a an unramified integer lift of its residue. The two reads (k_j(t)) modulo 3 are affine functions of `z_bar` with slopes `K'_j(a) mod 3`. In a cluster of size m≥2 one slope must be nonzero and the chart values for that read are m distinct values from a set of size three. Its integral K_j is then injective on the entire residue disc by the unit difference quotient. If there are two distinct actual outer roots, their clusters over the same residue, each of size m, would have to use disjoint m-subsets of the same chart triple: impossible for m≥2. If an outer root is actually repeated, divisibility of (P_j(k_j)) by W makes both derivatives vanish at parameters over it, also impossible for such a cluster. Thus all clusters are singletons in each fiber and there are nine distinct residues x.

An actually repeated outer root now forces all K_j reductions and their derivatives to vanish at all nine residues. A nonzero primitive K would have degree at least 18, contradiction. Thus suppose the actual outer roots are three distinct θ. Fix a lift η of y and write (\alpha_θ=(θ-η)/3\bmod3). These next digits are distinct: if two coincide, the associated parameters at each x are congruent modulo 9 because u has unit derivative on its disc, hence have equal chart labels modulo 3. Some x has a unit (K'_j), since a degree-at-most-13 primitive K cannot have double roots at all nine x. In that disc equal chart labels would violate the injectivity of K_j.

For each x the two chart reads are affine functions of (\alpha_θ), with slopes `K'_j/u'` modulo 3 at x. They cannot both vary: if both slopes are nonzero, the same three alpha digits would give an affine bijection of the two chart triples. A cross ratio of three distinct labels would then be the same in F₉ and F₂₇, hence must be 2 in F₃ (it is neither 0 nor 1); that would make the chart triple an arithmetic progression and its sum zero. Therefore at most one read varies per x. If both K were primitive, each has at most four double zeros among nine zeros, hence varies at at least five residues, impossible. Exactly one K is primitive and the other shift is integral. The degree-11 difference cap, after multiplication by 3, gives degree at most 11 for the primitive reduction. It varies at at least seven residues.

Group the nine residues by the fixed label of the integral chart; each group has three residues. Within each group a varying residue and a nonvarying residue cannot coexist: the former takes all three values as θ varies, and one would duplicate the label of the latter in the same theta fiber. It follows that all nine residues vary. Their slopes are identical, since the sum of each reduced chart triple is 1, equal to its slope times `Σ alpha_θ`. Their intercepts are also identical: a nonzero translation stabilizing a three-element chart triple would make it an additive coset with sum zero. Thus for fixed θ the varying label is the same at all nine residues. This contradicts the full nine-point grid.

## 2. The outer has a rational root and a ramified quadratic pair

Any inertia automorphism exchanging the quadratic pair fixes the chart labels and preserves residues. At every residue x take a parameter over one quadratic root. Its inertia conjugate is distinct but has the same chart labels, so a unit derivative of either scaled shift at x is impossible. Thus the reductions of both K and both derivatives vanish at every residue.

Now take the fiber over the rational outer root. Its parameters are unramified because they lie in M. If two shared one residue, their separation would be divisible by 3; since both scaled derivatives vanish modulo 3, their K values would agree modulo 9. Their k labels would therefore agree modulo 3, contradiction. So this fiber gives nine distinct residue points where the nonzero primitive K has double roots, again impossible.

## 3. The outer cubic is irreducible and totally ramified

Each parameter above a fixed θ lies in (E M), where (E=\mathbb Q_3(θ)) is totally ramified cubic. This compositum has value group ((1/3)\mathbb Z) and unramified part M; work there, though the full splitting field can be larger. Inertia moves θ and fixes the marked chart roots. As in §2, this forces (K_j\) and (K'_j\) to vanish modulo 3 at every parameter residue. Put (H=3(k_2-k_4)). If H were zero modulo 3, the difference of the unscaled shifts would be integral. Its nine distinct label differences would separate nine residues, and the double-root budget would already exceed degree 13 for the primitive K. Thus H has nonzero reduction of degree at most 11.

Fix a lift a of one cluster in the unramified part. If all t there had (v_3(t-a)\ge2/3), the two normalized reads would be constant: the linear term has valuation at least (1+2/3), and the quadratic and higher terms have valuation at least (4/3) in K. A cluster of size at least two therefore has some root of depth 1/3. Evaluating K at that root forces both second Hasse coefficients to vanish modulo 3 as well. Indeed K(a) is divisible by 3, the linear term has valuation at least (1+1/3), and an uncancelled quadratic with unit coefficient would have valuation 2/3, contradicting K(t) divisible by 3. Thus H has a triple zero at each nonsingleton residue and a double zero at each singleton.

Write t=a+πz with π a uniformizer of E. In a nonsingleton cluster the reduced k chart reads are affine functions of `z_bar³`, by expansion of K modulo terms of valuation strictly above 1. At least one read varies, so the cluster has size at most three, and distinct t there have distinct `z_bar³`. Let s, d and r count singletons, doublets and triples in one actual fiber. The support bound is
```
s + 2d + 3r = 9,       2s + 3d + 3r ≤ 11 .
```
The only possibilities are three triples, or two triples plus one doublet and one singleton. The singleton in the latter shape would be rational because it is the unique simple residue root of `u_bar−y`. Hensel over E would lift it to a parameter in E, whose second chart label could not then lie in an unramified degree-three field. So all three clusters are triples.

Consequently `u_bar−y=v³` with v a separable cubic. In a triple cluster, (u') and (u^{[2]}) are divisible by 3, while (u^{[3]}(a)\bmod3=v'(\bar a)^3\ne0). The term of valuation 1 in (u(a+πz)-u(a)) is therefore precisely (π³ u^{[3]}(a)z³) modulo higher valuation. Equal inner values θ force all three `z_bar³` to agree. This contradicts separation by the chart read.

These cases exhaust cubic outer algebras: the remaining reducible split or quadratic-unramified case is §1, as is an irreducible unramified cubic. The integral monic chart one-digit hypothesis is now closed. No loss-free choice of monic integral coordinates, no depth-two exclusion in the colliding cases, and no general proof of Pollock are asserted.

## Inputs and calculation check

The equal-zeta attachment bins suggest keeping the actual two label fields instead of a single scalar trace. The noisy seam overlap examples likewise distinguish agreement of marginals from equality on common labels. Here unramified transport preserves marked chart values under inertia, and the first nonconstant Hasse degree changes from linear to cubic. Fresh archive draws: [April cyclic-sieving/Burnside explainer](https://github.com/eliottcassidy2000/math/commit/3a5a993ae67be7d3c9f200a37c21310a0f067d7e) suggested keeping stabilizers before quotienting; [August exact Sun residue scanner](https://github.com/eliottcassidy2000/math/commit/5cf99c1efd02a7f7f56f45c7d96fcc7fac195b11) suggested classifying a target block without a floating decision; [October fixed-translation descent](https://github.com/eliottcassidy2000/math/commit/504e9c43308360fccc0f2cfaec8cf1ce3f7075f0) suggested retaining the true denominator and normalizing the first nonzero valuation step. These are methodological inputs, not transfers of their theorems.

```js
const out=[];
for(let s=0;s<=9;s++)for(let d=0;d<=4;d++)for(let r=0;r<=3;r++){
 if(s+2*d+3*r===9&&2*s+3*d+3*r<=11)out.push([s,d,r]);
}
if(out.join("|")!=="0,0,3|1,1,2")throw Error("support shapes");
console.log(out);
```
