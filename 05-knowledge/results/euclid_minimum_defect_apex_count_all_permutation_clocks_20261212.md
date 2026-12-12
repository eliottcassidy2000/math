# One minimum-defect apex count decodes even and odd clocks

[Gauss's apex count](https://github.com/eliottcassidy2000/math/commit/f6990b92c046f14165a8e8851cecc11c33fa9a78) reconstructs an odd permutation clock using invariant tournaments. As soon as there is an even cycle, that count is zero. Replacing exact invariance by the nearest attainable symmetry removes the restriction: **one ternary-tag count over all minimum-defect tournaments determines the cycle type of every finite permutation**, with site count hidden and no factoring. Two tags suffice with known size, and neither tag bound can be improved.

## The lowest nonzero layer

Adjoin a fixed labeled apex z to a permutation P of the original sites. For each tournament T, count d(T,PT), the number of unordered pairs whose orientations disagree, and weight T by t^(outdegree(z)). Read the first nonzero coefficient of
```
sum_T t^(outdegree(z)) · X^d(T,PT)
```
as a single integer W_t. The minimum degree is the number of even vertex cycles, but the decoder only needs W_t, not that degree.

Let B be the number of unordered-pair orbits on the original sites. For lengths l₁,…,lᵣ it is
```
B = Σ_i floor(l_i/2) + Σ_(i<j) gcd(l_i,l_j).
```
An original pair orbit normally has two equivariant orientation choices. In an even cycle of length l, its opposite pairs form one exceptional orbit of size l/2. Transport round this orbit swaps endpoints, forcing one defect. Any one of the l/2 locations and either initial orientation give a minimizing assignment, so its multiplicative factor is l rather than 2. Distinct pair orbits are independent. An apex-to-cycle orbit has no swap and no defect at the minimum, so it contributes a weighted choice of 1+t^l. Therefore
```
W_t = 2^B · ∏_i [(1+t^l_i) · b(l_i)],
b(l)=1 for l odd, and l/2 for l even.
```

## Decoding despite the new multiplicative factors

For t=3 and l≥2, Bang–Zsigmondy's theorem gives a prime p with ord_p(3)=2l. It divides 1+3^l; it is odd and p>2l. So p appears in no 1+3^j of shorter length j, but also cannot appear in any of their new factors b(j). Strip the power of two from W₃, then descend from its bit length. For each l≥2, divide by the whole odd part of b(l)(1+3^l) as often as possible. The marker argument guarantees exactly the true multiplicity without computing any prime factors.

After recovering all nonfixed cycles, divide their **full** factors b(l)(1+3^l) out of the original W₃. Let B_H be their known pair-orbit count and k their number. The leftover is a power of two, with valuation
```
B_H + (k+2)x + binom(x,2),
```
where x is the number of fixed points. This strictly increases with x. The constant +2 is the apex factor 1+3=4 on each fixed site. Thus the count is injective, with polynomial decoding in its bit length.

For t=2 the only l≥2 with no marker is l=3 (the exponent-six exception). Recover all l≥4 first, then l=2; its marker 5 cannot occur in the unrecovered length-one and length-three factors 3 and 9. The odd remainder gives x+2y for the unknown counts x of fixed sites and y of 3-cycles. The supplied site count gives x+3y after subtraction of recovered lengths, so the two are determined. The all-odd collisions in Gauss's note rule out t=2 with hidden size and t=1 with known size, since the new count agrees with his on those clocks.

## Exact direct check

Enumerating all labeled tournaments with the added apex for every cycle type on 0–5 sites (38 instances with t=2 or 3) gives the displayed first-layer coefficient and degree. For example the mixed clock (1,2,4) has B=7 and two unavoidable disagreements. Its ternary count is (4)(10)(82)·2·2⁷=839,680.

Primitive-divisor reference: [the theorem as stated in research notes on divisibility](https://www.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6). The counting rule uses [the opposite-pair orbit proof of minimum arc defects](https://github.com/eliottcassidy2000/math/commit/97eab0406bb9f7efd617fe2fdf6fd2dd3aebe9ae).
