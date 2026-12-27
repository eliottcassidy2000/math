# The ordinary ternary Hamilton cubic log needs only a linear and a constant correction

For independent ternary edges with tie probability τ≤τ₀<1, use the strict normalization of the [strict/weak Hamilton model](https://github.com/eliottcassidy2000/each-problem/commit/3edaced1b4a3c58a880363cba43c62460c83e514). Write a normalized centered arc as Z_e+U_e, with Z even under arrow reversal and U odd. Put v=E Z², μ₃=E Z³. In particular E Z=E U=E ZU=0. Attach a variable t to each centered edge in the normalized Hamilton polynomial H(t), so H(0)=1 and H(1)=H/EH. Let P be the factorial-corrected formal polynomial, in which its degree-d term is multiplied by (n)_d/n^d relative to H. First give P distinct edge variables; let C₃ be the sum of all its three-distinct-edge log coefficients (the squarefree connected cubic). Put L₁=(2/n)Σ_e Z_e.

**Proved coefficient identity with L² error:**
```
n [t³] log H(t) = n C₃ + 2v L₁ + 4μ₃/3 + O_L²(n^(-1/2)).
```
The error is uniform for τ≤τ₀. At τ=1/3, the lower-order correction is exactly L₁−1/3 up to the stated vanishing error. This is a formal coefficient result about the original factorial denominators and ordinary logarithm. It does **not** evaluate the log at t=1 or bound its higher-degree tail at order 1/n.

## Repeated-edge correction projects onto the first chaos

For each edge e, a_e=2Z_e/n. For adjacent e,f write p_ef for the product of their odd variables when read consecutively along the two-edge path (minus the product in the both-outward convention). Their degree-two squarefree log coefficient is
```
κ_ef=2(p_ef−Z_e Z_f)/n²,
```
and it is zero for disjoint edges. Indeed the pair path has two permitted orientations, whereas a disjoint pair has four. Write L_j=[t^j]log P(t) after equalizing edge variables. The ordinary cubic repeated-edge coefficients are a_e³/3 and −a_e κ_ef on e³ and e²f respectively, by expanding P₃−P₁P₂+P₁³/3. Thus
```
n(L₃−C₃)=(8/(3n²))Σ_e Z_e³
          +(4/n²)Σ_(e~f ordered)(Z_e² Z_f − Z_e p_ef).
```
The first sum is 4μ₃/3+O_L²(1/n). In the second, replace Z_e² by v and drop Z_e p_ef. The error is a sum of centered products on distinct pairs of edges: E(Z_e²−v)=0 and E Z_e U_e=0. Different unordered pairs give orthogonal terms, and there are O(n³) wedges, so the scaled error is O_L²(n^(-1/2)). Every edge has 2(n−2) adjacent edges, giving the projection 4v(1−2/n)L₁. This also shows which repeated terms cannot produce a new Gaussian at the n scale.

## Exact factorial restoration

Write g₂=n/(n−1), g₃=n²/[(n−1)(n−2)]. In the ordinary single-variable expansion, H₂=g₂P₂ and H₃=g₃P₃, and the linear coefficients agree. Expressing P₂,P₃ back through L₁,L₂,L₃ gives exactly
```
[t³]log H = g₃ L₃ + (g₃−g₂)L₁L₂
                     + 2 L₁³/[3(n−1)(n−2)].
```
Here n(g₃−g₂)→2. Also L₂=−v+O_L⁴(n^(-1/2)): its repeated contribution −Σ_e a_e²/2 tends to −v by independence, and its squarefree wedge terms have fourth moment O(n⁻²). For that fourth-moment bound each edge in a nonzero term occurs at least twice, giving at most four distinct edges, and each connected component uses at least two of the four wedges. Hence there are O(n⁶) labelings, against n⁸ in the denominator. The moments of L₁ of any fixed order are uniformly bounded by the usual repeated-index count for a centered sum. Finally L₃=O_L²(1/n), by the repeated-edge calculation and the squarefree connected-support estimate: the latter has O(n⁴) connected three-edge supports with pairwise orthogonal coefficients bounded by O(n⁻³). Consequently the factorial correction adds −2vL₁+O_L²(n^(-1/2)) at scale n. Combining with the repeated contribution yields the stated net +2vL₁.

## Strict/weak parity

On the same board the normalized weak channel replaces (Z,U) by (−rZ,rU), where r=(1−τ)/(1+τ). Hamilton path reversal makes the full polynomial even in the total number of U factors. Hence H_weak(t)=H_strict(−rt) identically as a formal polynomial, and the same substitution holds in the ordinary and squarefree formal log. Thus the opposite-sign read at cubic order does not require subtracting any four-edge wedge square. This parity or the coefficient theorem must not be used to neglect the higher odd-degree terms at t=1.

Archive lenses: the [shared-support versus spectator census](https://github.com/eliottcassidy2000/math/commit/1aaf0ab0a55a14fabcb46559d5a3176287a4e2d2) keeps named stars distinct from other supports; the [Fibonacci even/odd spectral split](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) is a parallel for projecting an operation before discarding its odd part; the [lattice-gas dictionary](https://github.com/eliottcassidy2000/math/commit/bb4b25f1b9791286371cd99b376a3d9aa934f5de) distinguishes a connected logarithm from raw counts. The [finite two-path wedge residual](https://github.com/eliottcassidy2000/math/commit/faee76fbf39feb5c92d3d079e826f614501043f2) is complementary: it controls the actual t=1 first residual, which the coefficient calculation here does not extend to second order.
