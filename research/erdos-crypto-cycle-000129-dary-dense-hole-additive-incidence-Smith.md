# 000129 — d-ary residue incidence over dense allowed sets has exact Smith d×n

Cycle 196/223. Independent combinatorial arithmetic. Generalize the one-hole cubic result of 128 to arbitrary arity and multiple excluded residues. This exposes an exact threshold sufficient for additive incidence rigidity, independent of a particular hole arrangement.

Let G=Z/n, A⊂G with k=n−|A| holes. Fix d≥3 and target sum s∈G. Form integer incidence M with rows A and columns all unordered d-element multisets from A of sum s. If d=3 and n>4k, or d≥4 and n>3k, then
coker M ≅ Z/g × Z/(dn/g), g=gcd(d,n,s),
where s is represented by any integer. In particular for zero-sum columns the result is Z/d × Z/n (in invariant-factor order); rank |A|. For one-hole cubic n≥5 this agrees exactly with cycle128. At d≥4 the additional filler pair improves the density threshold from 3/4 to 2/3. These are sufficient thresholds, not claimed sharp for every hole pattern.

## Difference transport
Let e_a be the generators in the cokernel. For each g∈G there exist x,x+g∈A since |A|>n/2. Define D_g=e_(x+g)−e_x. We show independence from the choice of x.

For d≥4 and any two choices x,y, the pairs (x+g,y) and (x,y+g) have equal sum. Complete them by the same d−2 allowed fillers: fix d−4 arbitrary fillers, then use A+A=G (follows from |A|>n/2) for the remaining two. Subtract the d-tuple relations.

For d=3 the common filler must be c=s−x−y−g, which might be a hole. Introduce an intermediate z∈A∩(A−g). Choose z avoiding both holes in s−x−z−g and s−y−z−g. At most 2k values forbidden in a set of size ≥n−2k; n>4k guarantees a choice. Two legitimate comparisons now imply the same D_g. This is a literal two-step repair for a missing third port.

For g,h, there is x with x,x+g,x+g+h∈A because n>3k. Therefore D_(g+h)=D_g+D_h. Let D=D_1, nD=0. All e_a=G₀+aD for a fixed G₀. Each d-tuple relation implies dG₀+sD=0 (at least one column exists by the density assumptions). Hence the cokernel is a quotient of the two-generator group with relations nD=0, dG₀+sD=0. Conversely e_a↦G₀+aD in that presented group respects every relation and is onto (some consecutive allowed labels give D, then any one gives G₀). Exact equality. The 2×2 relation matrix has determinant dn and entry gcd gcd(d,n,s), giving the stated Smith factors. Nonzero target s can fuse the two clocks genuinely, not merely change the choice of affine origin.

## Exact one-hole d-ary column count
For A=G minus t and zero target, the root-of-unity filter on unordered multisets gives
U_d(n,t) = (1/n) Σ_(m|n) [
φ(m) 1_(m|d) C(n/m+d/m−1,d/m)
− c_m(t) 1_(m|d−1) C(n/m+(d−1)/m−1,(d−1)/m)],
where c_m(t) is the Ramanujan sum. Derivation: for ζ^r of order m, ∏_(a∈G)(1−zζ^(ra))=(1−z^m)^(n/m). Omit the named residue t and extract z^d from (1−zζ^(rt))/(1−z^m)^(n/m). Group roots by exact order. This is integer counting, not an approximation.

At prime p>d, only m=1 contributes, so U_d(p,t)=C(p+d−2,d)/p. The kernel rank is U−(p−1). In particular d3 gives (p−1)(p−5)/6; d4 at p5 gives 7 columns, rank4, kernel3. Thus moving from ternary to tetrahedral labels destroys the full five-residue histogram rigidity even though the exact additive torsion remains controlled. This is a structural 3→4 arity threshold relevant to the physical prime-factor degree discussion, not a new actual four-factor rough chart (those cannot pass the earlier ultra-rough cutoff).

## Archive bridges
* [Ramanujan exact-period projectors](../07-reflections/lrc14-ramanujan-exact-period-projectors-codex-20260624.md): group by named root order rather than count identical spectral values separately.
* [Projective uniform-cycle Burnside correction](./projective-uniform-cycle-law-tournament-burnside-correction.md): the omitted label's contribution is an exact character correction.
* [Farey–Fibonacci additive basis carrier](../07-reflections/farey-fibonacci-additive-basis-carrier-s169.md): a short difference basis can repair a missing additive location without fabricating its actual membership.
* Cauchy's fourth-degree Newton obstruction and Gauss's tetrahedral repair motivate increasing arity. The present Smith result governs the discrete incidence shadow and is independent of the analytic product-width constraints.
