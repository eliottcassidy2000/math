# Tame ramification gives unbounded quotients of crossed-order Picard groups

The conductor-seven and conductor-nine computations of [Neményi](https://github.com/eliottcassidy2000/math/blob/12dd625eaeec08ac28ccb7a0bef7bc459a18340b/research/nemenyi-hodge-crossed-order-picard-conductors-seven-and-nine.md) give small global test cases. In the abstract normalized Mumford crossed order, there is no uniform Picard bound as the totally real cubic coefficient field varies. In fact, for **every finite abelian group B** there is a totally real cubic field for which B is a quotient of the kernel of Pic(R) → Pic(A), with A=Z²×O_F².

For each tame totally ramified prime p>3, the [local comparison order](https://github.com/eliottcassidy2000/math/blob/0250c1ac66d06796db024464f56cf6d77e51acb5/research/fermat-mumford-crossed-spectral-order-general-odd-primes.md) glues the first rational coordinate and the complementary cubic coordinate modulo the cubic maximal ideal. The local relative units are therefore F_p^×, read as the ratio of those two coordinates.

A global A-unit has rational component ±1 and cubic component v∈O_F^×. At a totally ramified prime, Norm(v) ≡ (v mod π)³ mod p: multiplication by v on O_F/pO_F has all three residue diagonal entries equal to v mod π. Since Norm(v)=±1, the residue ratio belongs to the subgroup killed by six. Consequently the product of quotients
```
∏_{p∈S} C_((p−1)/gcd(6,p−1))
```
over any chosen set S of tame totally ramified primes is a quotient of the kernel Pic(R)→Pic(A). Explicitly, the conductor square identifies that kernel with the product of local relative unit groups modulo the image of global A-units. Project onto the indicated tame components and then quotient by their subgroups killed by six. Both maps are surjective, and the global units die in the result. This formulation does not require the ambient class number to be one.

To realize an arbitrary product B=∏_i C_(m_i), choose distinct primes p_i≡1 mod 6m_i (Dirichlet). Set b=∏_i p_i and take a positive integer a divisible by b and large enough that 4a³>27b². The cubic X³−aX−b is Eisenstein at every p_i and has positive discriminant, so it defines a totally real field whose local extensions are totally ramified at all p_i. As every indicated cyclic factor has order divisible by m_i, the claimed quotient follows. Only the pure coefficient order is being varied; this does not show geometric cycle lattices or specific Mumford families realize these groups.

For a small check, a=b=13·19=247 suffices. Its tame factors at 13 and 19 give C₂×C₃, hence a cyclic quotient of order six even without any information about the wild primes.