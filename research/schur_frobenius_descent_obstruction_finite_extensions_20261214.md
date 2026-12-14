# Perfect Schur packing can fail Frobenius descent in every extension

Let p be odd, H=⟨2⟩≤F_p^×, h=|H| and I=(p−1)/h. Work on F_(p^n)^×/H. A packet is three distinct orbit classes with a literal Schur relation. Call a **packing** Frobenius-equivariant if x↦x^p permutes its triples; individual representatives do not have to be Frobenius-fixed. This strengthens the setting of the [finite-field palette theorem](https://github.com/eliottcassidy2000/math/commit/03b5f42699ffdcfb848290c7b06bdec9f2b0fc5b), which decides unrestricted perfect packing.

**Theorem.**
1. If p≡1 mod 3 and 3∤I, then **no finite extension admits a perfect Frobenius-equivariant packing**, even though every extension of degree divisible by three has an unrestricted perfect packing.
2. If p≡2 mod 3, the quadratic extension, the smallest unrestricted perfect extension, admits a perfect Frobenius-equivariant packing. There are exactly (p+1)/3 normalized trace-one seeds of each chosen nontrivial cubic color.

## The obstruction: fixed quotient classes split into eigenspaces

If 3∤n in part 1, cardinality already rules out perfection. Otherwise write n=3^e m with 3∤m and consider σ:x↦x^(p^m), of order 3^e. Set K=F_(p^m). If a σ-fixed quotient vertex belongs to a triple in a σ-invariant packing, σ must fix that triple setwise by disjointness. Since it fixes one of the three vertices and its order is odd, it fixes all three.

A class [a] is σ-fixed iff σ(a)=λa for some λ∈H with λ^(3^e)=1. Its eigenvalue λ is intrinsic because multiplying by an element of H does not change it. For each occurring λ the eigenvectors, together with zero, form a one-dimensional K-space: divide two solutions and their quotient is σ-fixed. Hence each occurring eigenvalue contributes E=(p^m−1)/h fixed classes. A Schur triple of fixed vertices lies entirely in one eigenvalue: representatives are eigenvectors since H is fixed, and if a,b are eigenvectors of different eigenvalues, their sum is not an eigenvector. If a,b have the same eigenvalue the sum has it too.

Now E=I(1+p+⋯+p^(m−1))≡Im≠0 mod 3, so each nonempty eigenvalue block must leave E mod 3 fixed classes unused. The λ=1 block alone proves the obstruction. More precisely every λ∈H of order dividing 3^e occurs: in the cyclic multiplicative group, a^(p^m−1)=λ is solvable because λ raised to the geometric sum of length 3^e is 1 (λ lies in K). Thus at least gcd(h,3^e)·(E mod 3) classes are forced out. Taking the full 3-primary Frobenius subgroup, not just the order-three subgroup, is essential to the every-extension conclusion.

## The positive quadratic case: use the trace-one line

Let L=F_(p²), p≡2 mod 3, and χ a cubic character of L. It kills F_p^×, hence H, and Frobenius inverts its colors. For a trace-one element x, set u=x^(p−1). This gives a bijection from the trace-one line onto the norm-one subgroup minus −1, with inverse x=1/(1+u). On that cyclic subgroup χ is nontrivial: a generator of L^× raised to p−1 generates it, and 3∤p−1. Also χ(u)=χ(x)^(p−1), so the two nontrivial colors each occur (p+1)/3 times on the trace-one line (the removed −1 has trivial color).

For any such x, the triple x+x^p=1 uses all three colors and is setwise Frobenius-fixed. Translate it by every class in ker(χ)/H: they partition the whole quotient, and Frobenius merely permutes the translating classes. At p=23 there are eight trace-one seeds per nontrivial color, giving an equivariant construction distinct from the unmarked seed count 64. More generally this seed also works unchanged in F_(p^n) whenever n is even with 3∤(n/2): the extended cubic character restricts nontrivially to the quadratic subfield by the exponent of the norm.

## Exact first obstruction: F_343

For p=7, n=3, h=3, E=2, all three eigenvalues in H occur. All six fixed classes are unavoidable leftovers, so at most 36 triples can respect Frobenius, versus the unrestricted optimum 38. The upper bound is attained.

For a compact reproducible certificate use F_7[θ]/(θ³−2), and encode a+bθ+cθ² by the integer a+7b+49c with a,b,c in 0..6. The following lines are literal Schur triples in this encoding (addition is digitwise mod 7). Take each line together with its first and second componentwise seventh-power conjugates:
```
8 17 25
24 50 74
52 109 154
56 133 189
58 143 152
59 136 195
60 111 164
62 89 144
71 246 317
155 156 311
169 171 340
158 174 325
```
The 108 entries represent distinct classes modulo multiplication by {1,2,4}; the six omitted classes have least integer representatives 1,3,7,21,49,147. Exact verification uses polynomial multiplication reducing θ³ to 2 and takes the minimum of the three encodings in each class. The count is an obstruction to an equivariant finite-field packing, not a claim about a cyclic ring modulo p^n or a global shtuka.
