# Several scalar norm budgets glue on the divisor lattice

[Euler's unequal power and norm count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b9b72a90d76a1109a298483cb53b89b1aa5aaa75/sources/witt-scalar-return-unequal-power-and-norm-budgets.md) gives the exact fiber of one norm inside a power-compatible logarithmic ball. A family of norms to different coefficient subfields has an exact joint law. Knowing each requested norm separately is not enough for arbitrary targets; the only additional checks are pairwise compatibility at the common subfields.

Let L/F be an unramified extension of degree h of p-adic local fields, with common uniformizer π, residue size q for F, absolute ramification e, and F_d the degree-d intermediate field, d|h. Set J=floor(e/(p−1))+1. Inside a power-compatible seed coset let the available units be u₀ U_r(L) modulo π^M, where r=max(J,k−v_π(n)), k is the power budget, and M=max(k, all norm budgets). For each norm N_(L/F_d_i), prescribe a target λ_i up to depth ℓ_i≥J. First require its target to match N_(L/F_d_i)(u₀) to depth min(r,ℓ_i); this is necessary and independent of the choice of u₀ inside its ball. For any two indices let g=gcd(d_i,d_j). Require
```
N_(F_di/F_g)(λ_i) = N_(F_dj/F_g)(λ_j) mod π^min(ℓ_i,ℓ_j).
```
Then there are exactly
```
q^[ h(M−r) − ∑_(g|h) φ(g) max( {0} ∪ {ℓ_i−r : g|d_i} ) ]
```
joint lifts in that seed coset; if one of the tests fails there are none. The formula also gives the inverse-limit statement for exact compatible targets. It applies to arbitrary unit targets. For nth-root targets and a power seed satisfying the bounded-seed tests, the pair conditions hold automatically as soon as all shallow norms agree at J: those descended norm targets are nth roots and have matching residues at J, so their quotient is torsion-free. If r>J, the exact root u₀ in the retained seed has every prescribed norm exactly for the same reason. Thus for genuine root targets advancing any set of norm depths, beyond J, cannot eliminate a surviving seed.

## The simultaneous trace model

On U_r, log and division by π^r turn the norm comparisons into trace congruences of depths t_i=max(0,ℓ_i−r). The preliminary test makes the right-hand sides integral. Norm compatibility becomes trace compatibility of these targets after projection to F_g, at the smaller positive budget; when one norm is read only through r its contribution to the pair test is already ensured by the preliminary tests.

Lift a normal basis generator of the residue extension L/F to the ring of integers. Its Galois conjugates form an integral basis by Nakayama. Trace to F_d sends each basis vector to the orbit sum indexed by its residue class modulo d; these orbit sums are an integral basis of F_d since the coefficient vector of an invariant element is constant on each corresponding orbit. Thus traces are just sums of coordinates along projections Z/h→Z/d. This description is valid even when p divides h.

For each prime ℓ dividing h, find bases along the chain of point coordinate spaces O_F^(ℓ^a), using the sum-to-parent map. It is split integrally by sending all a parent's mass to a distinguished child. At level a choose a basis of the kernel (differences between nondistinguished children and the distinguished child); extend earlier basis vectors using the same section. The number of basis vectors born at level a is φ(ℓ^a), counting one at level zero. Consequently projection to a smaller level keeps all earlier basis vectors unchanged and kills every later one.

Now use the CRT product of the prime-power index sets and tensor those bases. There are φ(g) coordinate directions born at each divisor g|h, and the projection to F_d retains precisely g|d. A direction seen by two norms lies in their gcd field. Pairwise compatibility therefore makes all readings on that very same coordinate consistent; its independent budget is the maximum requested among the norms that see it. All other coordinates are free. Counting integral coordinates modulo π^(M−r) proves the formula. It is a joint product after a single integral change of coordinates, not a multiplication of independently estimated norm-fiber sizes.

## Example and archive links

Over coefficient degree six, norms to degrees two and three at one extra digit leave two free digits per residue base: the two norms impose **four**, not five, independent linear conditions. The common degree-one norm is the shared condition. With respective excess budgets t₂,t₃ the exact loss is t₂+2t₃+max(t₂,t₃). Adding a degree-six norm at any digit can finally see the two directions born at six.

Three prior proof moves: [guarded Ferrers prime-coordinate boxes](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) identify independent prime factors but preserve the mark; [one marked Frobenius integral comparison](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) motivates using a single simultaneous basis; [separating a common direction before paying rank](https://github.com/eliottcassidy2000/math/blob/a33c4dfe147bfd8f477e9edca162ec186ce792cc/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md) prevents charging a shared scalar twice. This is a local marked scalar-return law, not an absolute shtuka or a uniform arithmetic height estimate.

## Bounded joint computation, without seed enumeration

For nth-root targets, [Shannon’s polynomial Smith calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f07da0e2cac098d7cd0be5bb5d4227fcf2beede9/sources/witt-scalar-return-polynomial-smith-without-seed-enumeration.md) extends directly to the shallow stage with all norms at once. Put a=min(k,J+v_π(n)). On the finite unit group modulo π^J take the single homomorphism to the product of the unit group modulo π^a (power n) and all the F_d_i unit groups modulo π^J (norms). The map is well-defined because n-th powers of U_J land in U_(J+v_π(n)) by log. Apply Smith on the marked digit presentations. The target's cokernel class tests existence and the kernel size gives the number S of seeds, using |ker|=|domain|·|coker|/|target group|. Multiply S by the displayed divisor-lattice fiber count. No requested norm digit beyond J, and no power digit beyond J+v_π(n), enters the finite Smith computation. The remaining higher digits are counted in a common log chart; the multiplicative seed tests cannot be replaced by separate image tests.
