# Erdős 367 and 935: exact block comparison and a three-site cubic-support test

The linked [Foundation-0 study](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures) contains `Erdos367FromAbc.lean` and `Erdos935FromAbc.lean`. Their upper-bound statements explicitly take `habc : FCAbc`; the unconditional theorem for 935(ii) is separate. The study reports replay of the upstream abc theorem and compilation of these consequence files. This note does not independently certify that upstream proof. [Formal statements for #935](https://thsis.org/problems/erdos-935); [Hughes's separate #367 formalization](https://github.com/scottdhughes/erdos367).

## Exact conversion

Set P=product of n+i, i=0..k−1. If B is the powerful part, then B(P)=(product B(n+i)) times exactly the product of the primes which occur to valuation 1 in at least one site but total valuation at least 2. A prime can contribute to that correction only if it divides two distinct sites, hence p≤k−1. Each such p can appear in the quotient to exponent at most 1+floor((k−1)/p). In particular

    1 ≤ B(P)/product_i B(n+i) ≤ product_{p≤k−1} p^(1+floor((k−1)/p)).

Thus the weak upper bounds for #367(i) and #935(i) transfer both ways with the same exponent. The conditional reduction is to the same obstacle, not two independent uses of abc. #935(iii) also follows from (i) for k≥3, but leaves room for separate restricted unconditional arguments.

## A restricted unconditional exclusion for #935(iii)

For three sites put D=squarefree kernel of n(n+1)(n+2) (odd valuations only), so P=D w². With X=D(n+1) and Y=D²w there is the exact equation

    Y² = X³ − D² X.

This is a nonsingular elliptic cubic for each D>0. Fix any eta>0. If B(P)/P≥eta, the product of primes with valuation exactly 1 in P is ≤1/eta. Suppose also that the primes with odd valuation at least 3 in P come from a fixed finite set S. Then D belongs to a finite set: it is a bounded singleton-prime product times a squarefree divisor of product(S). Baker's [effective integral-point bound for hyperelliptic equations](https://doi.org/10.1017/S0305004100044418) applied to the resulting finite family gives an effective last n. Thus every unbounded family with B(P)/P bounded away from 0 must introduce arbitrarily large primes with odd valuation at least 3. In fact the largest such prime tends to infinity along the family, not merely along a subsequence. This restriction concerns the moving cubic support, not a bound on the size of powers of primes already in a finite set. The same cofactor with two sites gives a quadratic Pell model, which is why the three-site hypothesis changes the available finiteness tool.

For any fixed longer window, B(P)/P≥eta bounds the product of singleton primes of *each* selected triple after accounting for primes ≤k−1: a prime >k−1 occurring once in the triple occurs once in P, and the others can multiply the triple singleton product by at most the primorial of k−1. The odd-valuation support of the triple differs from that of the whole window by additional primes ≤k−1 or primes belonging solely to discarded sites. Hence bounded odd-cubic support of the window gives bounded odd-cubic support of the first three sites, after admitting the fixed small primes. The same finite-family exclusion applies at every fixed k≥3. No conclusion is made when the cubic support moves, and the all-n upper bound remains unproved here.
