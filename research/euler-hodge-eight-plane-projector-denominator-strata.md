# The pinned eight-plane projector has explicit denominator frequencies

Combine the [marked Gram Smith law](./gauss-hodge-matching-plane-cube-gram-smith-all-dimensions.md) with the saturated integral inclusion of the pinned nine-generator lattice S in the unimodular ambient middle lattice L. The output of its rational orthogonal projector on an integral class does not merely have maximum denominator 2304: **exactly one third of the image classes modulo S attain that denominator**. The same count holds for integral inputs reduced mod 2304. More generally the exact frequency for every denominator is given by a product of truncated Smith factors.

Proof: orthogonal projection identifies the image of L with S*, since S is primitive and any integer functional on S extends to L, which is unimodular. Consequently the class of the projected vector mod S is uniform on S*/S when the input is uniform on L/NL for any multiple N of the exponent. The reduced denominator is precisely the order of this class. For the sextic the nontrivial Smith factors give p-primary types
```
at 2:  (2,2,2,5,5,5,8) as exponents;
at 3:  (1,1,1,2) as exponents.
```
For any prime p let e_p be the maximal exponent and a_p the number of factors attaining it. The fraction that fails to attain e_p is p^(−a_p): precisely the top slots must be divisible by p. Here both top slots are unique, so the fraction attaining the full 2⁸3² is (1−1/2)(1−1/3)=**1/3**. The proportion lacking the full denominator is therefore 2/3. More generally the fraction whose denominator divides 2^a 3^b is
```
2^[3 min(a,2)+3 min(a,5)+min(a,8)−29]
× 3^[3 min(b,1)+min(b,2)−5].
```
Taking adjacent differences in each prime coordinate gives the exact-order frequency. The exponent sum at 2 is 29; at 3 it is 5.

For any matching-plane cube with the same saturation hypothesis and d>2, the maximal factor d^(k−1)(d−2)^k is unique at each prime it contains, since the previous weight differs by the factor d(d−2). Thus the general full-denominator proportion is ∏_{p|d^(k−1)(d−2)^k}(1−1/p). This concerns all integral Betti inputs, not a sampling distribution on algebraic cycles, and does not produce the missing supported class.
