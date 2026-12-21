# Complete field-section obstruction for relay networks at p≥5

For an arbitrary directed elementary relay group G at p≥5, collapse reciprocal zero-cost components as in the [integral block model](littlewood-relay-zero-cost-block-ldu-and-complete-order.md). The canonical quotient
```
G → G/O_p(G) = ∏_C SL_(n_C)(F_p)
```
splits **if and only if every component with at least two slots has height one**. This includes cost-one cycles and any number of components. The key missing step in the [first obstruction](littlewood-relay-reductive-shadow-lifting-obstruction.md) is to conjugate a hypothetical section to have **no off-block entries mod p** before attempting the mod-p² transvection lift.

## 1. The three cohomology tests at field level

Let L=SL_n(F_p), n≥2, and let V be its natural module. Then H¹(L,V), H¹(L,V*) and H¹(L,F_p) all vanish. The trivial case is perfection: for n≥3 elementary roots are commutators of two roots, and for n=2 use a diagonal element with t²≠1 (possible at p≥5) to obtain the upper and lower roots as commutators. For n=2 on V or V*, the central −I acts fixed-point-freely, so comparison in the cocycle identity makes the cocycle principal.

For n≥3, first kill its restriction to the diagonal determinant-one torus by averaging (the torus has prime-to-p order). For a root transvection t_ij, its commuting diagonal subgroup given by d_i=d_j forces the cocycle value at t_ij to be fixed by that subgroup. It has zero natural and dual fixed spaces. At n=3 take diag(t,t,t⁻²) in the relevant order and t of multiplicative order greater than two. At n≥4 vary d_i=d_j=t, compensating on another coordinate; to move any one coordinate outside i,j, it also suffices to vary that coordinate and a second outside coordinate inversely. This verifies that no coordinate character is trivial on the subgroup. The transvections generate L, so the normalized cocycle vanishes.

## 2. Normalize a field section

Modulo p the relay group is U⋊∏ SL_(n_C)(F_p), with U the strictly block-unitriangular group on the zero-cost reachability DAG. This is the actual field image: internal transvections generate each SL block and pure zero-cost cross moves generate every allowed block of U. Write U=1+J where J is its nilpotent strict-block algebra.

Assume a section of the integral shadow exists. Restrict it to one named factor L=SL_(n_C)(F_p). Reducing mod p gives a section over L in U⋊L, i.e. a nonabelian cocycle into U. Filter U by 1+J^i. In J^i/J^(i+1), each surviving cross block is a full rectangular matrix space (products of the matrix units along the DAG paths generate the entire block). Under L only one chamber is acted on. Each cross block therefore consists of natural, dual, or trivial copies, never a tensor with both ends acted on by L. All H¹ for these additive modules vanish by the first step.

Induct on the filtration: project the cocycle to the current additive quotient, kill it by conjugation by a lift of the principal correction, and proceed to the next layer. Since J is nilpotent the cocycle is conjugate to the trivial one in U. Lift that conjugation back to G using surjectivity onto the field image. The normalized integral section now sends every element of L to the ordinary block-only field action modulo p.

## 3. No thick block can split

If h_C≥2 and n_C≥2, choose an order-p elementary transvection in L. Its lift is I+X where modulo p, X is supported only on the one matrix unit E in the C diagonal block. Thus write X=E+pY with compatible integer representatives, E²=0. In X^p every term with no pY vanishes, every term with two is 0 mod p², and with only one it contains consecutive E's somewhere (p≥5). So X^p is 0 mod p². In the binomial expansion of (I+X)^p the lower terms leave precisely pE modulo p², since E^j=0 for j≥2. This is nonzero on the thick C block and contradicts the lift having order p. This argument does not require any bound on round trips: their mod-p contributions were removed by conjugating the section first.

Conversely, when every nonsingleton component has height one, the independently generated field SL blocks act on their own slots and themselves give the section. Singleton heights are unrestricted. This exact test still concerns the finite relay group rather than its ordinary Aut stopping rung; p=2,3 are outside its scope.