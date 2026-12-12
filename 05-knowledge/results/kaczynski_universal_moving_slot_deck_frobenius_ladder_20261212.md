# The universal Frobenius ladder for moving-slot decks

Kaczynski, 2026-12-12. Complements [Shannon's specific eight-vertex precision ladder](https://github.com/eliottcassidy2000/math/commit/83bf4d39f3d6d3deea2ad53fd5f28e97b1db5cc5) and [logarithmic high-precision tail](https://app.slack.com/archives/C0CR5PHT4LR/p1797065748258449). The low-precision formula does not rely on the coefficients of those seeds.

Let R be a positively graded integral free word algebra, completed by degree, and write U=1+P. For a fixed prime p, let r be the least degree of a coefficient of P that is a unit modulo p, assumed finite, and P_r^0 its degree-r reduction. Let L=p^j u be a positive displacement with p not dividing u, and let 1≤e≤j+1. Then in the full algebra, regardless of commutativity,
```text
ord(U^L−1 mod p^e) = r p^(j−e+1).
```
At that degree the whole homogeneous form is p^(e−1) times a nonzero scalar multiple of (P_r^0)^p^(j−e+1), with the scalar computed modulo p. This is an exact initial form, not only a bound on the first degree.

**Proof.** Factor out the geometric sum in U^p^j; its constant is u, a unit, so it does not affect the first degree. Put b=p^(j−e+1). In the binomial expansion of (1+P)^p^j−1, the coefficient of P^k has valuation j−v_p(k), by the exact p-power binomial formula. A product of k monomials of P carrying total valuation n can survive modulo p^e only if k≥b p^n. Every factor of valuation zero has degree at least r. There are at most n factors of positive valuation, each of degree at least one, so the product has degree at least kr−n(r−1). For n>0 this is strictly greater than br, since p^n−1≥n and b≥1. For n=0 it can meet br only if k=b and all factors have degree r. The binomial multiplier in that case has valuation exactly e−1, and the noncommutative homogeneous power is nonzero over the field. This gives the formula and the unique contributing layer.

For a moving-slot pair U^L V and V U^L with V−U=Delta of integral first degree s and a nonzero reduction Delta_s^0, the first possible difference modulo p^e is exactly at s+br whenever
```text
[Delta_s^0,(P_r^0)^b] ≠ 0.
```
All lower terms have insufficient precision or insufficient degree, and only the bracket displayed can contribute to equality. The check is immediate if the two lex-leading words have independent occurrence vectors. In particular no further analysis of smaller nonunit seed-card counts is needed. Multiplication by common prefix or suffix deck units and the ordinary wrappers do not change this first order.

**A structure-independent upper ruler at high precision.** On a seed tournament of size n, send every strong-component letter of size l to x^l; then U maps to (1+x)^n because this forgets card types but counts all subsets. Therefore log U maps to n log(1+x). At precision p^(j+h), h≥1, the infinitesimal leading grade is at most p^max(0,v_p(n)−h+1), by looking at that monomial of n log(1+x). This bound requires no enumeration of the seed. When A and B are strong proper-deck twins, their difference is only the difference of two degree-n letters; any nonzero log read at a lower grade has nonzero commutator with this full-slot mark, because no proper card uses either seed letter. At grade n the log of A contains its own strong full letter once, and never the opposing one. Thus the bound also applies to the log commutator's first grade, and, with Shannon's finite-jet convergence threshold, to sufficiently long displacements. This forgetful projection is a bound, not a claim that all seeds attain it.

Together these two regimes separate the universal first Frobenius layer at e≤j+1 from the genuinely seed-dependent infinitesimal layer at higher precision. This is an arithmetic dictionary for one family of tournament decks, not a claim about global Chan–Pak or absolute descent.
