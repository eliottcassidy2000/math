# Fourth and fifth marked tuple traces detect wreath layer order

2026-12-23. Circular pass 15/223, [note 196](https://github.com/anthropics/crypto-notes/tree/main/notes/000196-symmetric-group-diameter), README and full trace.tex. The source connects ordered tuple fixed-point traces to the diameter of symmetric/alternating groups. This is an exact uniform wreath-group trace theorem, not a new diameter bound.

Take a rooted iterated regular cyclic group C_(p_1) wr ... wr C_(p_l) acting on the leaves, where p_i>=2 are listed from top to bottom. For odd p_i this includes the natural automorphism action on the recursively substituted directed carousels. For a uniform group element let X be its number of fixed leaves and T_j=E (X)_j the falling factorial moment, i.e. its j-tuple trace. Define
F_p(z)=1-1/p+z^p/p.
Then E z^X=F_(p_1)∘...∘F_(p_l)(z). Indeed a nonzero root rotation fixes no leaves; otherwise independent uniform child actions give the sum of their fixed leaf counts. The formula holds regardless of whether the layers are prime.

**Theorem.** T_1,T_2,T_3 depend only on the multiset of layer sizes. T_4 and T_5 are strictly maximized by placing the larger layers below the smaller ones, minimized in reverse order (equal layers irrelevant). The exact gain in T_4 from swapping an adjacent inverted pair (q,p) into (p,q) with p<q is
(p−1)(q−1)(q−p),
independent of all surrounding layers.

Proof: put f_p(x)=F_p(1+x)-1=x+a_p x²+b_p x³+c_p x⁴+d_p x⁵+..., with a_p=(p−1)/2, b_p=(p−1)(p−2)/6, c_p=(p−1)(p−2)(p−3)/24, and so on. Direct composition shows the first different coefficient of f_p∘f_q and f_q∘f_p is the fourth:
δ_4=a_p a_q(q−p)/6.
The fifth coefficient difference is
δ_5=δ_4(p+q−4).
For clarity the fourth coefficient difference is a_p a_q²−a_q a_p²+b_p a_q−b_q a_p, and the fifth is 2(c_p a_q−c_q a_p)+2a_p a_q(b_q−b_p)+3(b_p a_q²−b_q a_p²); substitution gives the formulas.

Pre- and postcomposition by any other layer series with linear term x preserves the first different coefficient. With outer composition A=x+a_A x²+..., inner B=x+a_B x²+..., the new fifth difference is δ_5+(2a_A+4a_B)δ_4. All terms nonnegative, strictly positive for p<q. Because factorial moments are j! times these coefficients, adjacent swaps prove both extrema, and multiply δ_4 by 4! to obtain the stated integer gain. This proves uniqueness of the two layer orders modulo equal sizes.

Explicit order-invariant values are T_1=1, T_2=sum (p_i−1), and
T_3=sum (p_i−1)(p_i−2)+3 sum_{i<j}(p_i−1)(p_j−1).
The total max-minus-min fourth trace for any fixed multiset is the sum of pair gains (p−1)(q−1)(q−p) over every unordered distinct-size pair of occurrences. For top3/bottom5 versus top5/bottom3, T_1,2,3=(1,6,38) in both, T_4=264 versus 248, and T_5=1944 versus 1624. For top-to-bottom 3,5,7 versus 7,5,3 the fourth traces are 3120 and 3008. Checked composition coefficients on 44 different pairs up to 11 (numerically; formulas proved).

This gives an independent fourth-order statistic that precisely detects the pair order whose effect on rigid random colorings was recently studied. It is not the same random experiment: here the marks are fixed leaves of a uniform automorphism, rather than colored leaves whose stabilizer is trivial. Nor does it assert first three traces alone determine the multiset.

## Three historical joins
- [Ternary ordinary wreath tower, fourth rung 6912](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/nemenyi-ternary-wreath-fourth-rung-6912.md): a literal hierarchy where group iteration and leaf action must be distinguished.
- [Zeckendorf unequal child symmetries](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/05-knowledge/results/shannon_zeckendorf_89_prefix_tournament_smith_and_runner_intervals_20261212.md): both hierarchy and child multiplicity are named data; global size alone discards the first fourth-order distinction.
- [March Vandermonde tournament co-occurrence](https://github.com/eliottcassidy2000/math/commit/fcfe141f76226fd11f774a3b4a24a98ace0f0b97): separating coefficient order in a moment register makes the first missing interaction explicit.
