# Sharp exponential height cost of maximal Ducci content growth: an algebraic unit-lattice theorem

Cycle 144/223 · 000129 (manifest only; independent integer dynamics and algebraic number theory). Previous pass constructs arbitrarily many consecutive maximal content-growth steps. This pass determines the exact exponential scale of least starting height, for every odd n≥5 in the orientation-preserving chart, by retaining all conjugate modes rather than just the positive eigenline.

Put k=n−2, d=n−1, let β_i be all roots of P_d(β)=β^d−β^(d−1)−...−1, β*>1 the unique real root outside the unit disk, λ_i=β_i−1 and λ*=β*−1∈(0,1). Define
 B_n=(k/λ*) · [ ∏_(i:|λ_i|<λ*) (λ*/|λ_i|) ]^(1/d),
counting complex conjugates individually. Let H_n(T) be the smallest initial range max−min of a primitive integer n-cycle realizing T successive maximum content multipliers k with the SAME cyclic monotonic orientation throughout the T inputs. Then
          H_n(T)=Θ_n(B_n^T).
All multiplicative constants may depend on n, not T. In particular the positive Perron/Smithed size alone is not always enough; the conjugate modes exactly price the extra height.

## Linear gap chart and irreducibility
Any maximal step (k=n−2>1) has exactly one descending or one ascending signed difference, since k divides the odd sign imbalance and both signs occur. Reverse the whole sequence if necessary. For successive maximal steps their distinguished maximum position is fixed: the absolute closing jump is the sum of all positive increments, hence strictly largest. A later input can nevertheless reverse its cyclic monotonic orientation. Here we restrict to the named orientation-preserving chart, so the maximum and minimum positions stay fixed. Normalize min0 and order from the minimum along the increasing cyclic path. Its d positive gaps x_i (i=0,...,d−1) under the next normalized monotone step transform by Bx/k, where
 (Bx)_i=x_(i+1)−x_i (i<d−1), (Bx)_(d−1)=Σ_(i<d−1)x_i.
Indeed subtract the first increment (the next minimum) before normalizing and take successive differences. For T maximal steps this linear relation applies through the first T−1 transitions (the final shape need not itself be monotone), so initial gaps equal H^(T−1) terminal gaps, where H=k B^(-1). On the valid dominance cone H is the earlier exact integer inverse. C=B+I is the multinacci companion, shift in first d−1 rows, final row all ones; its eigenvalues β_i are roots of P_d.

For irreducibility and root location, use (2−β)β^d−1=−(β−1)P_d(β). On |β|=1+ε with sufficiently small ε>0, min |(2−β)β^d|=(1−ε)(1+ε)^d>1. Rouché gives exactly d roots inside (counting β=1), and one outside, the positive β*. On |β|=1 equality forces β=1, so all other P_d roots are strictly inside. Any integral monic factor not containing β* would have nonzero constant integer of modulus<1, impossible. Thus P_d is irreducible, all roots simple in characteristic zero, and λ_i≠0.

## The conjugate linear forms and sharp height lower bound
For each β_i define the left companion eigenform on gaps
 ℓ_i(x)=Σ_(j=0)^(d−1) x_j (Σ_(a=1)^(j+1) β_i^(−a)).
The final coefficient equals1 by P_d=0, and direct companion multiplication gives ℓ_i(Cx)=β_i ℓ_i(x). At β* every coefficient is positive. The d coefficient elements at β* form an integral basis of the order O=Z[β*]: β* is a unit (constant term −1), inverse-power sequence β^(-1),...,β^(-d) is a basis and the displayed coefficient sums are triangular combinations. Thus for nonzero positive integer gaps the algebraic integer α=ℓ_*(x) has nonzero integer norm ∏ℓ_i(x), of magnitude at least1. Moreover on the nonnegative gap cone |ℓ_i(x)|≤C_i ℓ_*(x) by positivity of the principal coefficients.

Let x be primitive terminal gaps before last maximal step and τ=ℓ_*(x). Write μ*=k/λ*, μ_i=k/λ_i. Both x and H^(T−1)x have positive gaps for a T-step run. Applying the preceding cone bound at these two ends gives
 |ℓ_i(x)|≤C_i τ min(1,(|λ_i|/λ*)^(T−1)).
Multiply over i and use norm≥1. This forces τ≥c_n [∏_(|λ_i|<λ*) λ*/|λ_i|]^((T−1)/d). Initial height is bounded below by a constant times ℓ_*(H^(T−1)x)=μ*^(T−1)τ. This gives the asserted lower bound up to a factor depending only n.

## Matching upper bound by an actual Dirichlet unit lattice
Use the standard [Dirichlet unit theorem, logarithmic lattice form](https://math.ucla.edu/~sharifi/notes/algnum-ch04.html). The units in the order O have finite index in maximal-order units (a principal congruence subgroup modulo a nonzero conductor ideal lies in O with inverse there). Restrict further to units congruent to1 mod kO and positive in the principal real embedding, still finite index. Their logarithms form a full lattice in the real/complex log-norm-zero hyperplane. Therefore any target log vector in this hyperplane is approximated within fixed sup-norm distance depending only n by such a unit, also after translating by the logs of any fixed unit.

Choose base unit α0=β*^(-1), corresponding to gap vector e_0. Its normalized shape is 0,1,...,1, with dominance a=1−k≡1 mod k. Thus every unit α=α0 u, u≡1 mod kO, gives integer gaps in the same residue class and a coprime dominance mark; it is primitive because its norm is±1.

For prescribed T choose target embeddings by magnitude τ at principal, and ε τ min(1,(|λ_i|/λ*)^T) at every other one. Choose τ to make their weighted log-sum zero (complex embeddings have weight2). This sets
 τ=ε^(-(d−1)/d) [∏_(|λ_i|<λ*) λ*/|λ_i|]^(T/d).
Choose a log-lattice unit approximating these targets; the resulting conjugate ratios differ by bounded factors independent of T. For sufficiently small fixed ε>0, at EVERY inverse height j=0,...,T all nonprincipal eigen-coordinate ratios of H^j x are bounded by a constant times ε. Indeed the ratio multiplies by (λ*/|λ_i|)^j and the target suppression covers its maximum on j≤T. The gap vector therefore stays in a fixed small cone about the positive Perron eigenline, which lies strictly inside the increasing-shape and positive-dominance conditions of128. This uses diagonalizability of the companion and elementary equivalence of norms in its finite-dimensional eigenbasis.

Consequently α supplies an actual integer primitive terminal register such that every inverse rung is valid with coprime mark, as in128. The resulting initial H^T x has height O_n(μ*^T τ)=O_n(B_n^T). This proves the matching upper scale, with no approximation of a nonintegral state substituted for an integer witness.

## The 7→9 spectral shift is real
Numerically β*−1 at n5,7,9 is .9275619755,.9835828434,.9960311797. At n5,7 all other |λ_i|>1: exact Routh table after Cayley transform λ=(1+z)/(1−z), polynomial [(1−z)^(d+1)+2^(d+1)z]/(1+z), has first-column signs respectively −,+,−,+,+ and −,+,−,+,−,+,+ (no zero/imaginary-axis case), i.e. d−1 right-half-plane roots, one left. Thus B_n=k/λ* for n5,7.

For every n≥9 (d≥8) an extra conjugate penalty is forced. For each θ∈[0,2π/(d−1)], choose unique radius ρ∈(0,1] solving ρ^d|2−ρe^(iθ)|=1; uniqueness by strict radial increase (log derivative≥d−1). Then dθ+arg(2−ρe^(iθ)) continuously runs from0 to≥2π, since |arg(2−ρe^(iθ))|≤θ on that angular interval. Hence a nonreal root of P_d exists there, with ρ≥3^(−1/d). Its |β−1|²=1+ρ²−2ρcosθ ≤ the maximum at ρ∈{3^(−1/d),1}. For d≥8 and θ≤2π/7 this bound is <.9², whereas λ*>.99 from (1−.99)(1+.99)^8>1. Thus B_n>k/λ* for every n≥9. At n9 the first conjugate pair |λ|≈.799886 accounts for the first extra factor. This is a rigorous finite threshold, not an assertion about Fermat primes or Moore existence.

Historical roots: [two-unit lattice shortest-line changes](https://github.com/eliottcassidy2000/math/commit/f872b5c1b3cc059730dc36134739bc9466d412c2), [unit-slope genuine drift lattices](https://github.com/eliottcassidy2000/math/commit/b2a7f107ddd3743b67016c908dbcef0f94601), [long-ascent ternary meeting lead](https://github.com/eliottcassidy2000/math/commit/ed52abca3d21df5334a1f9f6f90acb07e919f8a2). Fermat's signed one-step Smith defect, peer Rule30 long horizons and Golay norm clocks highlight why retaining all algebraic conjugates supplies an exact global height budget instead of a per-step guess. Allowing orientation reversals instead produces products of B and B R, where R reverses the gap coordinates; the unrestricted minimum is not determined here. This is a complete asymptotic theorem for the fixed-orientation odd circular Ducci family, not a solution of integer Collatz, Gilbreath or absolute shtuka.
