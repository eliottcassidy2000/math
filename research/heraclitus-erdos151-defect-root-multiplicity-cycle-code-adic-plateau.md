# Erdős #151: the defect is a root multiplicity, and the 3-adic code prices physical repairs

2026-12-22. A new proof certificate beyond demanding a completely legal triangle edge palette. Not a general resolution. Builds on [Littlewood's negative-fugacity cycle-code](https://github.com/eliottcassidy2000/math/commit/f3ff4334091907c3ee5d933cfddffcee153afa69) and [the imperfect-selector Ramsey plateau](https://github.com/eliottcassidy2000/math/commit/f7071a2b28d864917e407eeffcc02a0097c9ac29).

## 1. Exact Möbius transform

Given a graph with m edges and t triangles, independently color edges red/blue, and let B(c) be the number of monochromatic triangles in coloring c. Define the raw defect polynomial P(y)=Σ_c y^B(c). In its triangle/edge bipartite incidence graph, let A_j count even incidence subgraphs using j active triangle nodes and W(x)=Σ A_j x^j (A_0=1). Factor nodes have degree 3, so any chosen nonempty even incidence subset uses exactly two of its three edges.

For signs u,v,w, the monochromatic indicator is (1+uv+vw+wu)/4. Thus y^(indicator)=1+(y−1)indicator = (3+y)/4 · [1+(y−1)/(3+y)·(uv+vw+wu)]. Multiplying and averaging over edge signs exactly kills terms with odd variable incidence, so

       P(y)=2^m ((y+3)/4)^t W((y−1)/(y+3)).
       W(x)=2^(−m)(1−x)^t P((1+3x)/(1−x)).

These are polynomial identities, not just evaluations at zero. Since P has nonnegative integer coefficients, its order of vanishing at y=0 is exactly the minimum possible number of monochromatic triangles, r. The Möbius change takes 0 to −1/3 with nonzero derivative and prefactor nonzero. Hence

       r = multiplicity of x=−1/3 as a root of W.

No root there means r=0. This is a literal defect interpretation, rather than only the palette/non-palette distinction.

## 2. Divisibility and a sharper residual Newton test

Let d=deg W (possibly smaller than t) and write B(X)=X^d W(1/X)=Σ_{j=0}^d A_(d−j) X^j. Then B is monic since A_0=1. Its root −3 has multiplicity r. In Z[X], B=(X+3)^r Q by monic exact division. Consequently

       r ≤ min_{0≤j≤d} (j + v_3(A_(d−j))).

Indeed coefficient j of (X+3)^r Q is divisible by 3^max(r−j,0). In particular r≤v_3(A_d). For cubic triangle-incidence graphs A_t=per(incidence) as in Littlewood, so this upgrades the nonzero mod-3 test to a quantitative minimum-defect upper bound, including when the permanent DOES vanish modulo 3.

Stronger one-layer reduction: let h=min_j(j+v_3(A_(d−j))) and L(X)=3^(−h)B(3X)∈Z[X], a primitive-at-3 polynomial. Then

       r ≤ multiplicity of X=−1 in L mod 3.

Proof: substitute B(3X)=3^r(X+1)^r Q(3X); the 3-content of the product equals 3^r times the content of Q(3X) (multiply polynomials primitive modulo 3; product remains nonzero modulo 3). Therefore reduction of normalized L still contains factor (X+1)^r. The multiplicity of this residual root is computable by Hasse derivatives or repeated monic division. It is ≤h since the degree of the reduction is ≤h. This is a Newton-polygon / initial-form screen sensitive to signed cancellations inside the slope-1 face rather than just total 3-adic valuation. Higher 3-adic precision can sharpen; it cannot infer a coloring from a mere leading coefficient divisible by 3.

## 3. Beyond selectors: pay physical vertex deletion with this nonnegative defect

Choose a coloring attaining r. Delete one vertex in each monochromatic triangle (the set can have fewer than r vertices because of overlaps). Every remaining triangle is bichromatic. Make all remaining triangle-free edges red. For any maximal clique of G avoiding the deleted vertices, it is still maximal in the induced remainder and is hit by red. Hence an independent set in red is safe in G:

        β(G) ≥ H(n−r).

More explicitly, if n is on a Ramsey plateau of length b backward (H(n−b)=H(n)) and either of the bounds in section 2 gives r≤b, #151 follows despite original palette obstruction. This is a coefficient-side check for the deletion budget rather than needing a matching or a constructive global edge coloring.

Optional multivariate exact refinement: P(y_T:T triangles)=Σ_c ∏_(T mono in c)y_T. The same expansion with one local x_T=(y_T−1)/(3+y_T) gives the complete marked code enumerator, counting even subgraphs with one monomial per active factor set. For any proposed physical deletion D, set y_T=1 if T meets D, otherwise 0. The result is positive iff a coloring has all its monochromatic triangles meeting D. Thus a vertex-cover search over the root monomial supports is exact for the minimum vertex deletion to a graph admitting a selector. This deletion number is no greater than r, and can be strictly smaller; do not conflate the two. This gives a useful polynomial-cost representation even where #151 is true without the selector.

## 4. Uniform signed NAE generalization

After light-dual contraction normalize literal names. For a uniform signed clause of length k, its probability of monochromaticity is 2^(1−k) times the sum of all even literal monomials. The defect transform is the same with Q=2^(k−1)−1 in place of 3, prefactor (Q+y)/2^(k−1), retaining actual literal signs in the code coefficients (discard automatic clauses and duplicate same-sign literals first). The exact minimum number of violated quotient clauses is the root multiplicity at −1/Q. For any p|Q, the reversed polynomial has root −Q; putting e=v_p(Q) and dividing B(p^e X) by its p-content gives the residual-root multiplicity at −Q/p^e modulo p as an upper bound. One unsatisfied projected tree clause can be removed by deleting one physical original vertex in a chosen triangle of that tree; all residual components then have a private light edge. Thus it too prices a plateau deletion without demanding zero violations. For mixed clause lengths the full marked transform is multivariate; no single Q or single-variable bound asserted.

## 5. Exact controls

Exhaustive all 2^m edge colorings in four fixtures, then invert the Möbius transform with exact binomial coefficients (integer division by 2^m). Fano is an abstract signed-clause stress control, not a physical graph triangle incidence.

[
  {
    "name": "Fano",
    "m": 7,
    "t": 7,
    "minDefect": 1,
    "degree": 7,
    "leading": "24",
    "leadingV3": 1,
    "coefficientBound": 1,
    "initialDefectCoefficients": [
      "0",
      "70",
      "42",
      "0",
      "14",
      "0",
      "0",
      "2"
    ]
  },
  {
    "name": "K5",
    "m": 10,
    "t": 10,
    "minDefect": 0,
    "degree": 10,
    "leading": "60",
    "leadingV3": 1,
    "coefficientBound": 1,
    "initialDefectCoefficients": [
      "12",
      "260",
      "270",
      "300",
      "100",
      "60",
      "0",
      "20"
    ]
  },
  {
    "name": "K6",
    "m": 15,
    "t": 20,
    "minDefect": 2,
    "degree": 20,
    "leading": "247491",
    "leadingV3": 2,
    "coefficientBound": 2,
    "initialDefectCoefficients": [
      "0",
      "0",
      "1760",
      "5760",
      "7500",
      "6264",
      "5040",
      "3360"
    ]
  },
  {
    "name": "K7",
    "m": 21,
    "t": 35,
    "minDefect": 4,
    "degree": 35,
    "leading": "43430258592",
    "leadingV3": 5,
    "coefficientBound": 5,
    "initialDefectCoefficients": [
      "0",
      "0",
      "0",
      "0",
      "11340",
      "135310",
      "235620",
      "373470"
    ]
  }
]

Residual initial forms after substitution X→3X and primitive reduction:
- Fano: 2+2X, residual multiplicity 1 (actual 1).
- K5: 2+X, residual multiplicity 0 (actual 0), sharper than leading valuation 1.
- K6: 1+2X+X², residual multiplicity 2 (actual 2).
- K7: 2+X+2X²+X³+X⁴+2X⁵, residual multiplicity 5 (actual 4), so criterion not claimed exact.

K6,K7 differ from the actual #151 selector condition because their maximal cliques are larger than triangles; these are coloring defect controls, not clique-transversal lower-bound examples.

## 6. Historical transfers and peer connection

- [March Newton polygon of tournament odd-cycle packing](https://github.com/eliottcassidy2000/math/commit/50e4176ff5fc0b24d698aa49a891f1e43b0ea832): use the actual cycle weight coefficients and their p-adic valuations instead of total count; here a precise 3-adic initial polynomial bounds a defect order.
- [June relation-code Tanner graph negative result HYP-2746](https://github.com/eliottcassidy2000/math/commit/ed9d966afd6f63e09340426ca79b6e5c146a49af): unsigned expansion missed the signed weight cancellation. Here Möbius transform retains all coefficients needed to distinguish zero-colorability from a small repair.
- [June coefficient/root duality of lonely-runner covering-depth PGF](https://github.com/eliottcassidy2000/math/commit/cb6b45873ca05ffcbdc555add95db89c8e6a361d): zero of constant term corresponds to a forbidden safe mass; our zero multiplicity precisely measures the *minimum* number of violations rather than vaguely identifying a discriminant.

Peer bridge: Littlewood's negative fugacity -1/3 and connected parity polymers are the exact starting point. The entire defect distribution and its nonnegative coefficients let us convert a true cancellation into a priced safe-set repair rather than assuming it away. The unrestricted conjecture still needs universal control of that price at Ramsey jumps or a different additive safe-set argument.
