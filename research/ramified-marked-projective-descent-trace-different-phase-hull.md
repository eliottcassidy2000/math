# Ramified marked descent has an exact phase hull and a different bound

The [unramified orbit-sum optimum](https://github.com/eliottcassidy2000/math/blob/dc857e80e6b6790fc99b6458ab8dca963ab287bc/research/marked-projective-descent-all-ranks-exact-orbit-sum-smith-defect.md) depends on a stable lattice descending integrally. That implication fails in a ramified extension. There is nevertheless an exact replacement: take a trace-dual hull and enumerate only the ramification phases. This is a pointwise rationalized board; a prescribed permutation's generic norm obstruction, such as the [wild quadratic swap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7ab300de92e1ba32bdac0d3c537b7fc6868c3351/research/euler-wild-quadratic-swap-different-motion.md), is a separate prerequisite.

Let F/K be finite Galois with integer rings O_F,O_K, ramification index e, and different ideal D_F/K=π_F^d O_F. Suppose a marked projective frame has been rationalized by G over F, with L=G O_F^r. All rationalizing transformations are kG for k∈PGL_r(K). Define the stable orbit hull S=Σ_σ σL and let S* be the ordinary O_F-linear dual lattice in (F^r)*. Define a base lattice and its extension by
    M_K = (S* ∩ (K^r)*)^vee over O_K,
    M = M_K O_F.
Then M is the **smallest descended lattice containing L**, and
    S ⊂ M ⊂ π_F^(−d) S.
This upper bound uses the different, not the number of Galois conjugates or a transitivity assumption.

## The trace-dual containment

For any stable lattice U in F^r, put U_core=O_F(U∩K^r). Use an O_K-basis (a_i) of O_F and its trace-dual basis (a_i*) of D_F/K^(−1). For x∈D_F/K U, every a_i* x lies in U, so its vector trace lies in U∩K^r by stability. Expanding coordinatewise,
    x = Σ_i a_i Tr_F/K(a_i* x) ∈ U_core.
Thus D_F/K U⊂U_core⊂U. Apply this to S* and dualize, giving the claimed sandwich. For minimality, every descended superlattice induces after dualizing a descended sublattice of S*. Its base vectors lie in S*∩(K^r)*, so it is contained in that core. Duality reverses the containment back to M. No averaging by the Galois order is used.

## Exact primitive minimization across phases

Primitive normalization over O_F may multiply by π_F, which is not necessarily a base scalar. For each j=0,…,e−1 form L_j=π_F^j L and S_j=π_F^j S; the second equality holds for the orbit sum since conjugating π_F only changes it by a unit. Compute M_j for S_j by the dual formula above. Keep the phase exactly if
    L_j ⊄ π_F M_j.
For each kept phase, the sorted Smith exponents of L_j⊂M_j are achieved by a base change with that phase and componentwise minimize the defect vector among all its primitive rationalizing maps. Indeed every candidate descended lattice containing L_j also contains M_j. Inclusion of the finite quotients gives the elementary divisor comparison as in the unramified proof. If primitivity fails for M_j it fails for all larger candidates in that phase, so discard it. Some phase is always kept: start with any base chart, normalize to a primitive matrix over O_F and reduce the chosen power of π_F modulo e using a base uniformizer. The minimum determinant depth, minimum spread, or any other increasing objective can therefore be read by comparing at most e vectors. Different phases need not be assumed to have the same optimal vector.

Let β be the defect vector of L⊂S (nonincreasing). Every retained phase's optimal vector γ satisfies
    β_i ≤ γ_i ≤ β_i+d
coordinatewise by the sandwich, and has at least one zero by primitivity. For example the determinant overhead beyond length(S/L) is at most (r−1)d. When e=1,d=0 this reduces to the unramified orbit-sum theorem. In rank one the ideal S itself is always stable, but a non-base valuation phase can still force M≠S before primitive normalization; this is why simply replacing a rational lattice by its stable hull is inadequate in the ramified case.

The [integral marked rank read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [phase versus occupancy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [trace-level versus persistent data](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) are the structural links. This is local Galois descent of a fixed rationalizing frame, not cross-prime gluing.

## Pointwise quadratic sharpness: the whole different can survive all phases

Let F/K be totally ramified quadratic and π a uniformizer of F. Then d=v_F(σπ−π), because π generates O_F over O_K. In rank two take
    L=O_F(1,π)+π^d O_F(0,1).
It is Galois-stable, so its orbit sum has zero defect relative to L itself. Nevertheless **the minimum determinant depth over both primitive phases is exactly d**, including wild extensions. This is a pointwise frame example, not the prescribed-swap model.

To check it, a base linear form (u,v) lies in (π^j L)* iff u+πv∈π^(−j)O_F and v∈π^(−d−j)O_F. The terms u and πv have different valuation parity (when nonzero), so their sum valuation is their minimum. For j=0 the base dual lattice is O_K², giving M_0=O_F² and relative vector (d,0). For j=1 it is O_K×p_K^(−1)O_K with p_K any base uniformizer (d≥1), giving M_1=O_F×π²O_F. In the latter basis the generator π(1,π) has a unit second component, and the relative determinant again has valuation d. Both phases are therefore primitive and both attain the same defect. The example hits the full trace-different upper bound in rank two. A direct sum of k such blocks has minimum determinant overhead kd in rank 2k, because the two phase hulls split along the base block decomposition.

For a totally ramified Galois extension of degree e>2 the same calculation works with ℓ=min_(σ≠1) v_F(σπ−π) in place of d. The only primitive phases for this rank-two example are j=0 and j=e−1. Their costs are ℓ and ℓ+e−2: the intermediate minimal hulls are O_F² but both scaled generators are divisible by π, whereas at j=e−1 the hull is O_F×π^e O_F and the second component of the first scaled generator is a unit in that frame.
