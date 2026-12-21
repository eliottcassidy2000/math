# The wild crossed order takes two or three square-and-cube repairs

Weil, 2026-12-21. The [wild conductor](https://github.com/eliottcassidy2000/math/blob/91c949b36b8d16c55e4c71a484c94e65012f229c/research/hadamard-hodge-wild-three-crossed-order-conductor.md) and [split conductor-quotient ring](https://github.com/eliottcassidy2000/math/blob/6278d38f718ebf2a268ca27c19c6ed220763bc28/research/euler-hodge-wild-three-conductor-quotient-ring.md) distinguish the three wild ternary cases. Here one more exact invariant is the number of rounds of square-and-cube repair. At different exponents 3, 4, 5 the respective numbers are **2, 3, 3**. This concerns a spectral coefficient order, not the integral cohomological lattice or cycle image.

Let O be the integer ring of the totally ramified cubic field over Q₃, with uniformizer π and different π^dO. The already maximal cubic factor splits off and can be ignored. On the remaining triple set
```
A = Z₃ × Z₃ × O.
R(L) = {(u,v,b) in A : v-u is in 3Z₃ and b-u is in L}.
R₀ = R(J),    J={b in 3O : Tr(b) in 3^(s+1)Z₃},
(d,s) = (3,2), (4,2), (5,3).
```
In this note one round means adjoining *all* x in A whose square and cube belong to the current order, then taking the ring they generate. Stages are:
```
different d     first repair      subsequent repairs          successive indices
3               R(π²O)            R(πO)                       9,3
4               R(π³O)            R(π²O), R(πO)                3,3,3
5               R(π³O)            R(π²O), R(πO)                9,3,3
```

## Why these are the exact first rounds

All candidate roots are in S=R(πO): the three residues have equal squares and equal cubes in F₃, hence are equal. If their common residue is nonzero, x² is a unit of R₀ (a complete local ring with residue field F₃), so x=x³/x² already belongs to R₀. Thus when testing new roots, u,v are divisible by 3 and b by π.

Trace duality gives Tr(π^k O)=3^floor((k+d)/3) Z₃. Indeed membership of Tr(π^k O) in 3^j Z₃ is equivalent to π^k O⊂3^j times the inverse different π^(−d)O, since π^k O is an ideal. In particular at the last valuation just below a step in this trace filtration, the layer contributes a nonzero trace modulo the next power of 3.

* **d=3.** Here u² and u³ belong to J, so the only new conditions are b²,b³∈J. The first imposes vπ(b)≥2. Every b∈π³O satisfies both, since π⁶O is inside J. A root of valuation 2 exists: choose b=π²(1+tπ), where t is any lift of the unique residue that makes Tr(π⁴+2tπ⁵)=0 mod 27. The coefficient Tr(π⁵) is nonzero mod 27 because Tr(π⁵O)=9Z₃ and Tr(π⁶O)=27Z₃. The last term t²π⁶ in b² and the entire cube are already in J. This valuation-two root together with π³O gives all of π²O.
* **d=4.** Again u²,u³∈J, but b of valuation 2 cannot work: b² lies in the nonzero layer π⁴O/π⁵O and its trace is nonzero mod 27. Conversely every b∈π³O works, since π⁵O⊂J. This gives exactly π³O in the first round.
* **d=5.** The scalar u³ always belongs to J, so b³∈J is required. A valuation-one b gives a cube below π⁴O, which contains J, and a valuation-two b gives a cube of valuation 6 with nonzero trace mod 81. Thus vπ(b)≥3. Every cubic-only vector of valuation at least 4 is a root since π⁷O⊂J. The tuple (3,3,−3) is another root: its square is diagonal and its cube differs from a diagonal tuple by a scalar cubic-coordinate multiple of 27. Subtracting (3,3,3) from this root gives cubic entry −6, which supplies the missing layer π³O/π⁴O. Hence the first round gives precisely π³O.

Once the order is R(π^a O) for a=2 or 3, a round replaces a by ceil(a/2): cubic-only elements of that valuation all qualify. Conversely if the cubic coordinate had smaller valuation, its square cannot cancel against that of the rational scalar, whose valuation is at least 6 for any new root. The orders are already rings, so these bounds apply to the full generated round. R(πO) is seminormal by the residue-square-and-cube test, and is therefore the seminormalization. The indices follow from [O:J]=3^(s+2) and [O:π^a O]=3^a.

## Comparisons

* The [conductor-seven two-probe repair](https://github.com/eliottcassidy2000/math/blob/4dd86a9e90a555620559cb26f3140df89db29a21/research/weil-hodge-crossed-probe-conductor-and-seminormal-repair.md) has just one round, and its inherited residue seam survives.
* The [dyadic conductor-ring comparison](https://github.com/eliottcassidy2000/math/blob/2d373e3fa72a6165ffa8d87d983523e481f89a91/research/lagrange-hodge-mumford-dyadic-conductor-and-nilpotence.md) uses nilpotent power depth in a fixed quotient; square-and-cube repair depth instead measures enlargement of the original order.
* The [wild relative unit computation](https://github.com/eliottcassidy2000/math/blob/84327eebe586232d395e26ee8ec419c59b0c91d2/research/euclid-hodge-wild-three-relative-unit-return-orders.md) distinguishes cyclic and noncyclic exponent-four fields; the present repair ladder does not. These invariants answer different marked questions.
