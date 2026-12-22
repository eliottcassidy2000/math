# A Perron lower bound for signed decimal quotient shells and an inverse-limit square obstruction

Status: proved. Extends the [exact disjoint shell quotient bank](https://github.com/eliottcassidy2000/math/commit/a7fdadec44c81e2ee3e3886d3f14980aeffe180e). The statements below are 10-adic compatibility results; they do not construct a positive ordinary integer square quotient.

Let

    T_d={s/a mod 10^d : a binary decimal unit ending 1,
           s signed ternary decimal word ending epsilon=+1 or -1}

where both digit words have length d and digits of s lie in {-1,0,1}. Write T_infty for the corresponding quotient of infinite 10-adic digit tapes. In the digit metric, two values first differing at place j have distance 10^(-j).

**Theorem.** Put lambda=3+sqrt(5). Then |T_d| >= c lambda^d for a positive absolute constant c, and

    log_10(lambda) <= dim_H T_infty <= log_10(6).

In fact this lower bound is realized entirely inside the fixed residue cylinder D=81 mod100. This is a genuine exponentially growing subtree, not simply a lower bound from enumerating one depth. All its infinite branches lift to compatible signed-numerator and binary-denominator 10-adic words.

## Exact two-type extension tree

Fix a named quotient residue D mod 10^d and one representation (a,s), choosing a in [0,10^d) and writing s as the signed integer from its digits. Set c=(s-Da)/10^d, an integer, where D is the least nonnegative representative. On extension by one digit put

    a'=a+b 10^d, s'=s+t 10^d,
    b in {0,1}, t in {-1,0,1}, D'=D+e 10^d.

Then the necessary and sufficient congruence is

    e = c+t-epsilon*b mod10,

since a ends in 1 and D ends in epsilon modulo10. The six choices (b,t) give four consecutive possible e residues. The two middle positions each have two representations distinguished by a newest denominator bit. They can be ordered so that their difference in s' is epsilon*10^d and their difference in a' is 10^d. For their next carries c'_1,c'_0 we obtain the exact identity

    c'_1-c'_0=(epsilon-D')/10.

Except for the sign convention, this is an observable first derivative of the quotient compatibility relation.

Now restrict to D=81 mod100 (nonempty at depth two: a=11,s=-9 works). Here epsilon=1, and the difference in those next carries is 2 modulo10. The same holds at every later depth. Call a node rich if it has two representations whose carries differ by 2 or -2 modulo10.

- From ANY node, choose one representation. It gives four distinct child residues, including two rich children from the middle positions. Select two children as ordinary and two as rich.
- From a rich node, use the two witnesses. Their four-position intervals are translated by two on Z/10; hence their union contains six distinct children. The two middle positions in each interval give four distinct rich children: the middle pairs are disjoint under translation by two. Select the remaining two as ordinary.

An ordinary designation does not forbid extra witnesses: it only uses one. Therefore we can prune to a fixed two-type tree with offspring matrix

    A = [[2,2],
         [2,4]].

Its Perron eigenvalue is 3+sqrt(5), and its positive right eigenvector can be chosen as (1, (1+sqrt(5))/2). The distinct named child residues live on disjoint decimal cylinders, so the growth estimate follows exactly.

Assign each chosen edge from type i to j conditional probability v_j/(lambda v_i). These probabilities sum to 1 at every node; telescoping bounds every depth-d cylinder mass by a constant times lambda^(-d). The mass distribution principle gives Hausdorff dimension at least log_10(lambda) for this subtree. The trivial 2*6^(d-1) pair count gives dimension at most log_10 6 for the full quotient set.

For any infinite selected branch, the joint binary/signed representation spaces are compact. For each depth the corresponding congruence condition is clopen, nonempty and nested; hence there is one common infinite pair (a,s) representing the whole quotient. The lower bound genuinely concerns T_infty, not a sequence of unrelated finite-depth witnesses. In particular the exponential rate of growth of |T_d| is at least 5.236..., compared with the trivial upper bound 6.

## Actual binary-unit square quotients in the 10-adic completion

There is a related obstruction to proving the ordinary square-quotient conjecture by suffix consistency alone. Let

    R_d = {b/a mod10^d : a,b binary decimal units ending in 1}.

At each node choose a representation and extend both words by binary digits. The quotient lift rule is the same except epsilon=1 and t now belongs to {0,1}. This gives three consecutive next-digit choices e=c-1,c,c+1. Thus every node has at least THREE distinct children and each fixed nonempty cylinder admits a regular ternary subtree. Compactness as above gives genuine infinite binary-unit quotients.

For any fixed valuation r>=3 start with b=1+10^r, a=1 at level r+1. Its descendants all give 10-adic ratios m with v2(m-1)=v5(m-1)=r and m congruent to 1 mod 8 and mod 5. Every such m has a square root in Z_2 x Z_5, by the standard odd-unit square criterion over Z_2 and simple-root Hensel over Z_5. Chinese remaindering identifies this product with Z_10. There are therefore uncountably many 10-adic unit roots n with

    n^2 * a = b

for two actual infinite binary 10-adic units a,b, and the chosen valuation r. The set of ratio values has digit-metric dimension at least log_10 3 by the uniform ternary subtree; the squaring map is 1-Lipschitz in this metric, so its root preimage has at least that dimension as well. At every finite depth d>=r+1 the subtree supplies at least 3^(d-r-1) distinct ratios and eight compatible square roots per ratio modulo 10^d (four 2-adic and two 5-adic residues).

This is a precise local/global distinction. A positive ordinary integer root n and finite decimal packets a,b must satisfy an actual termination or reciprocal high-mantissa condition. A consistent infinite 10-adic suffix bank is not enough. The construction does not imply a nontrivial ordinary integer n belongs to this set, nor refute the square-quotient conjecture.

## Archive transfers

- [September THM-4504 inverse Collatz tree and Moran function](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1) measures a growing inverse family by its actual contraction and branch inventory. Here the Perron matrix is exact after marking the two-representation state; no random Collatz model is needed.
- [July THM-1272 prefix chamber tail cut](https://github.com/eliottcassidy2000/math/commit/be554e74461a2cdf70e854ecc15c47b9c02ed602) retains separate prefix chambers and one-body information instead of using a scalar aggregate. Here the carry difference of two named witnesses, not their quotient alone, increases the provable descendant budget from four to six.
- [Reciprocal monic Hensel lift](https://github.com/eliottcassidy2000/math/commit/b9f27ef7f71c346a09e34868943848d2ad42b279) separates a unit reciprocal witness and its lifted root. Our denominator is a unit throughout the inverse system, and existence of the 2- and 5-adic square roots is a separate local lifting argument.

This complements Gauss's exact finite shell densities and the reverse-carry square-quotient searches. A proof for all ordinary square roots will need information beyond local suffix compatibility; the prime-gap and pi assertions remain separate.
