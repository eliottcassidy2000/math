# Exact reflected repunit anomaly for every stride in odd bases >=9

2026-12-22. Extends the [odd-stride dichotomy and finite signed-word criterion](https://github.com/eliottcassidy2000/math/commit/0e47ef318b3cec4d7aa8dd8a8ea070237692c249) and Euler's [exact first even stride](https://github.com/eliottcassidy2000/math/commit/0a1253d7ff653b2e89b4f2a27cdfae4c4792c571). For every odd radix b>=9, the power-fiber anomaly is completely classified for ALL strides h, not only h=1,2.

**Theorem.** For odd h, extra dyadic depth occurs iff b−1 is a power of two, in which case the maximal extra depth is v2(b−1). For even h, extra dyadic depth occurs iff b−1 or b+1 is a power of two, in which case the maximal extra depth is v2(b²−1)−1, independent of h. All nonqualifying radices have no new fibers in any reflected-repunit power. Radices 5 and 7 need a separate analysis and are not covered by this theorem.

## Reduce by repeated doubling

Recall the signed-word criterion. Write B=b^h, V=v2(B−1), L=oddpart(B−1). A difference on the binary Cantor set, eligible for a power of B+1, has numerator A=A0+B A1 over B²−1; A0,A1 are signed h-digit words. Equivalently C=A0+A1 has coefficients in [-2,2] and must be divisible by L. Every such C admits an actual split coefficientwise. Extra depth is max(0,V−v2(A)), equal to max(0,V−v2(C)) since A−C=(B−1)A1.

Suppose h divisible by four, write v=h/2, U=b^v, and split C=C0+U C1 into two length-v words with coefficients in [-2,2]. Odd factors of U−1 and U+1 are coprime. Since v even, v2(U+1)=1, and the odd part of U+1 is (U+1)/2. The congruence C≡0 modulo this factor forces it to divide C0−C1. But
```
|C0−C1|<=4(U−1)/(b−1)<(U+1)/2
```
for b>=9. Hence C0=C1, and C=(U+1)C0. The remaining odd-divisibility test is exactly oddpart(U−1)|C0. Conversely every allowed C0 gives this repeated-half C. The valuation increments are both exactly one: v2(B−1)=v2(U−1)+1 and v2(C)=v2(C0)+1. Thus **the maximal anomaly depth and the complete allowed C-word condition descend unchanged from h to h/2**. Repeat to h=2u with u odd.

## The only remaining even-stride case h=2u, u odd

Write U=b^u, alpha=v2(b−1), beta=v2(b+1). Put a=oddpart(b−1), c=oddpart(b+1), and
```
R=(U−1)/(b−1)=1+b+···+b^(u−1),
S=(U+1)/(b+1)=1−b+···+b^(u−1).
```
Both R,S are odd for odd u. The tests on C=C0+U C1 are
```
aR | C0+C1,      cS | C0−C1.
```
Each left combination has coefficients in [-4,4]. Its magnitude is at most 4R. If a>=5 the first relation forces C0+C1=0. If c>=5 the second forces C0−C1=0, because 4R<5S for b>=9 (R/S<(b+1)/(b−1)<=5/4). If a=3, the only possible nonzero first combination is ±3R, whose coefficients are all odd (±3). If c=3, the only possible nonzero second combination is ±3S, whose coefficients alternate ±3. These signed representations are unique in the allowed coefficient range, since a first difference of coefficients has magnitude at most 7 in either comparison and b−1>=8.

The odd parts a,c are odd. For b>=9 they cannot both belong to {1,3}: if both were 3 their corresponding even numbers would have difference divisible by 3; if one were 1 and the other 3, the equality of their difference to 2 forces b=5 or7; both powers of two differ by two only at b=3. At least one odd part is therefore >=5.

If the other odd part is also >=5 both combinations vanish. If the other is 3, a nonzero combination would have odd coefficients, whereas the first zero combination forces the other to be twice an integer coefficient at every digit; impossible. Thus no anomaly unless a=1 or c=1.

If a=1, c>=5 forces C0=C1. Choose C0=C1=R, a legitimate all-one word. Then C=(U+1)R, has v2(C)=beta=1 since b−1 is a power of two with b>=9. This is optimal because any allowed nonzero C factors U+1 and has valuation>=1. If c=1 choose C0=S, C1=−S, giving C=(1−U)S, valuation alpha=1, again optimal. In either case V=v2(B−1)=alpha+beta, so maximal extra V−1 is v2(b²−1)−1. Repeated-doubling reduction carries this exact value to all higher even strides. Odd h was proved in the prior note.

This is a uniform classification in b and h, rather than a finite enumeration at h=2 or4. It shows why a Fermat-shaped OR Mersenne-shaped base suffices in the even branch, but only Fermat-shaped in the odd branch. It does not restrict the actual number of Fermat primes.

## Three archives
- [Fermat fixed square depths](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-fixed-square-depths.md): later squarings preserve a marked low register rather than creating a new one. Here each repeated doubling beyond the first preserves the anomaly depth exactly by a copied-half factor.
- [Dyadic square summand Fermat/Mersenne boards](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/dyadic_square_summand_fermat_mersenne_20261205/README.md): the neighboring square pair's two legs live in distinct charts. The two odd divisibility tests here literally distinguish the plus and minus legs.
- [Two odd-stride reciprocal-gap leading constant](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard_two_odd_stride_exact_gap_leading_constant_20261214.md): odd strides carry an actual repeated-root residual; this classification uses the odd core of the stride as the irreducible joint comparison, with later doublings collapsing to copies.
