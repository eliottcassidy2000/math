# The 31 maximal isotropic gluings of the nine-clock

The nine-clock here is the duad graph KG(6,2). Starting from the [complete six-degree register](https://github.com/eliottcassidy2000/math/blob/9a47e19599874b3170ad0c1ba614b0235e57c023/research/nine-clock-complete-nine-adic-degree-register.md), we classify *all* inclusion-maximal isotropic subgroups of its ternary monodromy pairing. There are 31, all of order 81. Six-label relabeling has three orbits, of sizes 1, 10 and 20. Only the elementary group 3G is invariant under every relabeling, and every choice leaves the same order-three residual pairing, with self-pairing 1/3 on either nonzero class.

## Pairing and marks

Write G = {d mod 9 : sum(d)=0}/<3·1>, with d the six-degree register. With the positive graph Laplacian convention the form is b(d,e)=7(d·e)/9 mod 1. Indeed on the total-zero duad space L=5I+CᵀC and CCᵀ=4I+J, where C sends duads to their two endpoint counts. Thus L⁻¹=I/5−CᵀC/45 there. The monodromy definition via inverse Laplacian ([Shokrieh](https://arxiv.org/abs/0907.4764)) gives the claimed ternary factor because −5⁻¹=7 mod 9. The relation 3·1 pairs trivially with total-zero marks.

Let B=3G. Then B is isotropic of order 81. Let ρ be reduction mod 3 to W={d in F₃⁶: sum(d)=0}, so ker ρ=B. The dot form on W has radical F₃·1. An order-three lift of this radical line is a=1−6e₁. It has b(a,a)=1/3 and pairs trivially with B. Consequently B is maximal, and any isotropic subgroup with first-digit image contained in the radical is contained in B: if an order-three class has nonzero constant first digit, it differs from a or −a by a vector of B and has the same nonzero self-pairing.

## Classification by a balanced split and a digit choice

A vector d in W has d·d=0 iff the three multiplicities of 0,1,−1 are all multiples of three. This follows by adding and subtracting the sum and square-sum congruences. Nonconstant isotropic d therefore has two values, each occurring three times. Modulo constants, the resulting projective isotropic lines correspond bijectively to the ten unlabelled 3|3 partitions. There are no isotropic planes in W/F₃·1: representatives of distinct lines may be made balanced ±1 sign vectors, and with overlap k of their positive shores their dot product is 4k−6. Distinct partitions give k=1 or 2, so it is nonzero mod 3.

An isotropic subgroup's first-digit image can contain no nonzero constant: every lift of any nonzero constant has the form ±a+b with b∈B and self-pairing 1/3. The image thus injects to W/F₃·1 and has at most one dimension. For a fixed isotropic nonconstant first-digit vector d, there exists a lift x of self-pairing zero: adding 3z changes x·x mod 9 by 6 d·z, and d·z on W is onto. All such lifts with the fixed digit are one coset under B∩x⊥, of order 27 by the same surjectivity. The unique maximal subgroup with this first-digit line is therefore
`H_d = <x> + (B∩x⊥)`.
Here 3x lies in that intersection and has order three, so |H_d|=9·27/3=81. An isotropic subgroup with this image is contained in H_d, and no enlargement can change the image or its kernel. This also proves maximality by inclusion, not just the largest possible size.

For each partition there are three first-digit lines: the two shore values can be {1,−1}, {0,1}, or {0,−1}; the last two cases are counted modulo global multiplication by −1, leaving *two* choices of which shore has value zero. Thus the ten partitions give ten symmetric-value lines and twenty zero-marked-shore lines. The corresponding S₆ orbits have sizes 10 and 20, with B the singleton orbit. The same orbit sizes hold under A₆: each stabilizer contains an odd transposition within one shore.

For every H_d, modify a by an element of B to kill its pairing with x, using the same nonzero linear functional d·z. Its self-pairing remains 1/3 and its constant first digit keeps it outside H_d. It generates H_d⊥/H_d, which has order three by nondegeneracy. The case H=B follows directly. No self-dual isotropic subgroup exists, or could have existed, since |G|=3⁹.

## Check and limits

Independent exhaustive replay: enumerate the 9⁵ total-zero six-tuples, choose the representative whose last coordinate is 0,1,2 by subtracting a multiple of 3·1, and collect B by tripling. For each non-B tuple x with x·x=0 mod 9 collect the set {kx+c : 0≤k<9, c∈B, x·c=0 mod 9}. Deduplicate, then add B. This gave 19,683 register elements, 31 subgroups, orbit sizes 1,10,20 under adjacent label transpositions, and 243 elements in each orthogonal complement. In each quotient the two nonzero classes gave 7x·x=3 mod 9.

Compare the [Petersen cut/K₆ and tripled K₅ gluing](https://github.com/eliottcassidy2000/math/blob/cf139df8fa4392b4071adcf20b4daab8206012b2/research/petersen-k6-cut-lattice-k5-orthogonal-complement.md): its index-81 graph glue cancels the matching ternary forms entirely, whereas none of the order-81 nine-clock choices does. Equal sizes do not constitute a transfer. This classification concerns the finite graph form; it is not an identification with an elliptic pairing, a square-gap rail, or a Gilbreath or absolute-shtuka result.
