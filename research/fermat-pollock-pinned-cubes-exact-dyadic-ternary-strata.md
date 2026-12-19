# Pinned Pollock cubes: exact dyadic coordinate and ternary product strata

This refines [Shannon's local FCC target image](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-pollock-fcc-hadamard-markoff-local-image.md) and [Hadamard's non-paired Pell branch](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md). The divisibility statements concern coordinates in the **full**, half-Hadamard chart, not the smaller integer-deviation chart.

For F(x)=(x³−x)/6, let the singleton be m and the other four shifted indices be m+(±u±v±w)/2 with an even number of minus signs. Here u+v+w is even. Their five tetrahedral values sum to m³ exactly when

    3m (u²+v²+w²) + 3uvw = m(m²+5).                  (1)

The distinction is between the existence of any solution locally and which named coordinates may occur in it.

## At 2: exactly one coordinate in 8Z₂, and two odd

For m odd, an all-even point fails modulo 4 because the right side is 2 modulo 4. FCC therefore gives exactly two odd coordinates; name the even one w. In (1) the norm is 2 modulo 4, so the product must be 0 modulo 4, forcing 4|w. The norm is now 2 modulo 8 and m²+5 is 6 modulo 8. Therefore 8|uvw, hence 8|w. Nothing stronger is forced at 2.

In fact, choose any odd v, any w in 8Z₂, and either u_0=1 or u_0=3. Put u=u_0+4t. The residual R(t) of (1) is divisible by 8; after dividing by 8 it is

    R(0)/8 + (3m u_0+3vw/2)t + 6m t².

The coefficient of t is odd, the quadratic coefficient even. Its difference quotient at any two arguments is odd, so this polynomial permutes every dyadic residue ring. There is one and only one solution t per 2-adic branch. Thus each sheet is precisely a pair of graphs over the free odd coordinate and the 8-divisible coordinate. No omission of the sign of the product was used.

For k≥3 there are exactly 3·2^(2k−2) labeled FCC solutions modulo 2^k. For each choice of the even slot there are 2^(k−1) choices for v and 2^(k−3) for w, and four choices of u: two branches, each with one free top bit. Exhaustive replay agreed for m in {1,3,5,9,15,27,75,215} and k=3,4,5,6. Since all w in 8Z₂ have equal continuation counts at every precision, the conditional fraction with v₂(w)=j is exactly 2^(2−j) for j≥3 in the normalized local count.

## At 3: every allocation of the product valuation actually lifts

Write m=3^a m_0 with a≥1 and 3∤m_0. Equation (1) gives

    v₃(uvw) = a−1,

because (m²+5)−3(u²+v²+w²) is a unit. In particular the coordinate plane construction is impossible over Z₃ itself. Conversely, choose any nonnegative i,j,k summing to a−1. Substitute u=3^i U, v=3^j V, w=3^k W into (1) and divide by 3^a. The result reduces to UVW=2m_0 modulo 3: each coefficient of the square terms is divisible by 3. For arbitrary 3-adic units U,V, the resulting polynomial in W is linear with nonzero slope modulo 3, and all higher coefficients vanish modulo 3. Thus its difference quotient is a unit everywhere and it has one unique unit root. All C(a+1,2) allocations occur locally, not just one distinguished product route.

For example, m=75 has a=1, so all three deviation coordinates must be 3-adic units; the signed Pell seed has coordinates (29,16,25), with the even slot 16 divisible by 8. This is an independent check of both necessary conditions.

## Consequence for the search

For odd m divisible by 3, a positive pinned search can choose which coordinate lies in 8Z and which two are odd, then distribute v₃(m)−1 among all three rather than asking a quadratic pair to supply the absent 3-adic unit. The exact local charts let one solve for a coordinate at each finite modulus and give a verification count. Neither CRT nor the unique local root puts an integer inside [Paley's bounded real component](https://github.com/eliottcassidy2000/abstract-structures/blob/e7bf505340f3f98a0d849a8fff387b867e30d8a8/abstract-concepts/pollock-pinned-fcc-shell-exact-positive-region.md); that is the remaining step. Nor does this replace [the unit-singleton repair](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md), which is a different chart when pinning fails at 3. See the [formal five-tetrahedra target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) for the unrestricted problem.
