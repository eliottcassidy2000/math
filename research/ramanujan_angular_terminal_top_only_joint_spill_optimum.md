# The exact joint spill when only the top reciprocal input is used

In the terminal rank-two transpose model of ambient depth b≥2, write the normalized lift y=Nw as in the [terminal code theorem](https://github.com/eliottcassidy2000/math/blob/05e412fa50a468d5e0dcb4448d440eb28f943ffe/research/ramanujan_angular_transpose_terminal_mixed_layer_digit.md). Prescribe the depth-one word f, require all other leading digits zero, and restrict w to reciprocal depth b. Let ρ(f) be the fewest weighted projective linear-form powers representing the binary degree-j form f. The exact minimum number of nonzero corrections above depth one, **counted jointly across all layers**, is

    ρ(f) · ((b−2)(p−1) + p−j).

This is for the top-only reciprocal construction. It does not exclude a cheaper lift using lower reciprocal inputs. The [individual-layer theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c9818bde29ef11e9e601f96d346e19dfe90fa4b7/sources/scalar-angular-prescribed-first-digit-each-layer-spill.md) allows all reciprocal levels and may choose a different lift for each layer.

## Why splitting early cannot lower the joint bill

Push the top reciprocal coefficients down the projective reduction tree and reduce these masses mod p. Each root with a nonzero total contributes one elementary power to f, so there are at least ρ(f) such roots. For a parent of nonzero mass, let m be the number of its children with nonzero masses a_i at distinct child labels t_i. There is at least one. Its output sibling fiber matches it uniquely under the rank-two pairing, and the normalized response modulo the next digit is the polynomial

    P(x) = Σ_i a_i (t_i−x)^j.

It has degree exactly j because its leading coefficient is a unit times the parent mass. In particular the fiber costs at least p−j marks. There is also a stronger estimate when m is small. Put k=p−1−j. Away from the child labels, use (t_i−x)^j=(t_i−x)^(-k). The common numerator has degree at most k(m−1) and is nonzero (at each pole, its corresponding term is nonzero). Thus at most k(m−1) additional zeros occur away from the m poles. The fiber costs at least

    (p−1) − (p−j)(m−1).

This is the same rational zero bound used in the [second-relaxed shallow calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a4b51824c207b107a38367b64246f1b4dfca2e75/notes/scalar-angular-depth-two-second-relaxed-all-prime-erasure.md), here used to compare one local saving against all future descendant costs.

If there is one generation left, the lower bound is p−j. Suppose H≥2 generations remain. The m nonzero-mass children lead to disjoint subtrees, each costing at least (H−2)(p−1)+(p−j) by induction. Adding their costs to the stronger local estimate gives at least (H−1)(p−1)+(p−j). The reason is that each extra child costs at least p−j downstream, which is as much as it can save at the current parent. Zero-mass subtrees are omitted from this lower bound; any further corrections there only add to the bill. Initial H=b−1 proves the claim.

## Attainment at all layers together within the top-only chart

Take a shortest weighted-power decomposition of f. For each participating root, send its mass down one child at every nonterminal generation, so the sole occupied sibling fiber at that generation has exactly p−1 nonzero responses. On the last generation use the [exact p−j correction construction](https://github.com/eliottcassidy2000/math/blob/91b64b57be1cbd7812aed4f4ccadaed8b66d6697/research/ramanujan_angular_transpose_terminal_top_spill_exact.md): prescribe j exact output zeros and the parent's total in a Vandermonde system. This keeps all earlier masses unchanged and uses p−j terminal marks, with no later-digit spill at the chosen zeros. Different roots have disjoint matched output fibers.

Example: p=5, j=2, f=XY has ρ(f)=2. At b=4 the top-only joint optimum for layers 2,3,4 is 22, realized by 8,8,6. The unrestricted separate-layer lower bound is 18; whether lower reciprocal inputs can improve the joint 22 is a different question. This is a scalar integral support result, not a projective Lean comparison.
