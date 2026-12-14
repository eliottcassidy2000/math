# Signed Collatz on mixed odd tables: the full branch-conjugacy group

Extend the [coprime-to-three rigidity and pure 3-power analysis](https://github.com/eliottcassidy2000/math/blob/9ee802977a9655ef7f788f9065c40a2d61b10cb4/research/signed_collatz_odd_table_conjugacy_rigidity_prime_power_three_20261214.md). For odd M≥3 consider both branch labels H(x)=x/2, O_±(x)=(3x±1)/2. We classify all permutations J intertwining the plus and minus diagrams, without imposing an odd-function condition. Negation provides one conjugacy. These are modular branch diagrams, not an assertion about integer Collatz cycles; integer parity guards are not part of the diagram.

**Result.** If 9 does not divide M, negation is the unique signed branch-conjugacy. If M=3^a b with a≥2 and 3∤b, the choices relative to negation are exactly the independent groups below. They are read from inverse-doubling cycles on the reduced modulus M/3 and their lifts. Mixed composite moduli can admit conjugacies that are **not** odd; mod 45 already does.

## 1. The two maps force the complete fixed part

Write J as negation composed with a permutation C commuting with H and O_+. H fixes only zero, so C(0)=0. For 3∤M, the quotient of the permutations O_+H and HO_+ is translation by 1/4. Commutation and the anchor zero force C to be the identity.

Now assume 3|M and let I be the image of O_+, the class x≡2 mod 3. This image is preserved by C. The two maps O_+ and H² O_+ H^(−2) have the same linear part and constants 1/2 and 1/8 respectively. Their outputs differ by 3/8. Both commute with C and both take values in I, so C commutes **on I** with translation by 3/8, without using an inverse for O_+. Translation is transitive on I because gcd(3/8,M)=3 in the modular sense. C fixes O_+(0)=1/2, hence fixes I pointwise, and by H fixes the other nonzero class mod 3. Thus O_+ commutation is now equivalent to
```
C(x) ≡ x mod M/3 for every x,
```
because O_+(C(x))=O_+(x) exactly when 3(C(x)−x)=0 mod M. Conversely, any H-equivariant permutation with this reduction property that fixes all units mod 3 commutes with O_+. If a=1, the remaining elements have 3-component zero and are uniquely specified by their reduction mod b. This proves uniqueness in that case too.

## 2. Read the remaining choices from the cycle fibers

For a≥2 let π reduce mod M/3. A reduced H-cycle has length l. Choose one reduced vertex. Its fiber has three elements, on which H^l induces a monodromy permutation μ. A permutation above this fixed reduced cycle that commutes with H is determined by a permutation of the chosen fiber commuting with μ: propagate the choice along H, and closing up is exactly commutation with H^l. Therefore each reduced cycle whose 3-component is divisible by 3 contributes a symmetric group S₃ if μ is the identity, a group C₂ if μ is a transposition, or C₃ if μ is a 3-cycle. In the zero reduced cycle C also fixes zero, but μ is already a transposition fixing it when a≥2, so the C₂ factor remains. All reduced cycles with 3-component a unit have no choices by §1.

There is an arithmetic version of the same rule. Use CRT to split the reduced ring into 3^(a−1) and b, and let l_b be the H-cycle length of the b-component.
- If the reduced 3-component has valuation 1≤v≤a−2, its cycle length is 2·3^(a−v−2). A lifted point has 3-component period three times longer. The full reduced length l is the least common multiple with l_b. The lift length is still l if 3^(a−v−1) divides l_b, and 3l otherwise. Hence μ is the identity or a 3-cycle, respectively.
- If the reduced 3-component is zero, the three lifts have 3-components 0, 3^(a−1), −3^(a−1) (with the same b-component). Then H^l fixes zero and swaps the two others exactly when l=l_b is odd. This gives C₂ for odd l_b and S₃ for even l_b.

This formula uses the ordinary multiplier order on the b-layer of the *particular* reduced point, not necessarily the order on units of the full modulus b.

## 3. Odd functions and finite checks

At M=45 (a=2, b=5), the reduced nonunit-mod-3 layers correspond to the b-cycles at zero (length 1) and the nonzero elements (one cycle of length 4). The full group is C₂×S₃ of size 12. On the chosen fiber above b=1 in the length-four cycle, switch 3-components 0 and 3, fixing −3. Extend by H. This does not commute with negation: negation moves b=1 to b=−1 by two H steps, but exchanges the opposite 3-components 3 and −3. H² on those 3-components is the identity, and the chosen switch does not commute with their exchange. Thus the resulting C and J are not odd. For M=63, two nonzero b-cycles have length 3, so there are three C₂ factors and eight conjugacies. In pure 3-power degree every layer is one cycle and its rotations remain odd, as in the earlier result.

For arbitrary M the group size is computed by enumerating the reduced H-cycles and their three-point fiber permutations, without listing candidate permutations of the entire table. The result does not identify prime labels, which are labels on the integer source tables, not residue classes of this finite diagram.
