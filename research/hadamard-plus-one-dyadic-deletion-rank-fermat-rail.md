# Exact plus-one dyadic deletion ranks at the Fermat-type moduli

Follow-up to Erdős's general residue-indicator ANF and Mersenne deletion-span theorem (seminar 1797990507.258839). This is pure cyclic group-ring algebra of Boolean weighted sums, not an application to any cryptosystem or a primality test.

Set q=2^e, m=q+1, e>=1. Take n>=e+1 independent binary variables with weights chosen from ±2^j modulo m, j=0,...,e-1, and assume each of the e sign-paired weight classes occurs at least once. For a Boolean function F on the m residue labels, evaluate f(x)=F(sum w_i x_i mod m). As in the previous deletion formulation, its ANF coefficient on S is the pairing of F with prod_{i in S}(1+X^{w_i}) in F_2[C_m].

**Theorem.** For 0<=t<=e the rank of the bank of coefficients from deleting at most t variables is exactly
  R_t=sum_{j=0}^t C(e,j).
Consequently the smallest possible degree of a nonconstant residue predicate is n-e; exactly two (complementary) residue predicates attain that degree. More generally the number of predicates of degree at most n-t-1 is 2^(m-R_t). This is a complete deletion-rank ladder for every such weighting, not just distinct addresses or prime m.

Proof. Work in the augmentation factor A=F2[X]/(1+X+...+X^{m-1}), dimension m-1=q. The group ring decomposes into this factor and the trivial X=1 factor because m is odd. Every factor 1+X^{w_i} is invertible in A: the weights are units mod m, and X is never 1 at any root of the augmentation polynomial. Let B be the product over all variables, invertible in A. A deletion product becomes B times the product of the inverses of the removed factors; because t<=e<n, each original coefficient lies in the augmentation ideal and is faithfully represented in A.

Put Y=(1+X)^-1 in A. Since X^q=X^-1,
  Y^q = 1/(1+X^-1) = X/(1+X) = Y+1.
Conversely X=1+Y^-1. Therefore Y generates A, and its minimal defining polynomial is exactly Y^q+Y+1: its degree is q, equal to dim A. Hence 1,Y,...,Y^(q-1) are independent.

The inverse of a deleted factor of weight +2^j is Y^(2^j), and the inverse for -2^j is 1+Y^(2^j). Expand any deletion product of length<=t into products of at most t dyadic powers. Repeated powers of the same index merge (Y^(2^j))^2=Y^(2^(j+1)); each merge decreases the factor count. At the top Y^q=1+Y, so a highest carry resets to zero or to the lowest dyadic factor without increasing count. Repeating yields only powers Y^d, d<q with popcount(d)<=t. Conversely choose one physical variable from each needed weight class; its inverse factor is either Y^(2^j) or 1+Y^(2^j). Expand the product of Y powers in these inverse factors and constants. It is a combination of actual deletions of at most t distinct selected variables. Thus the deletion span, after the common multiplication by B, is exactly that binomial monomial bank. Counting gives R_t.

Orthogonality to the high-degree coefficient rows is precisely the degree budget. Full augmentation rank q at t=e implies only constants can have degree<n-e. Rank q-1 at t=e-1 gives a two-dimensional annihilator (two constants and two complementary nonconstants), proving the exact minimum. The marked full augmentation lift is essential; n>=e+1 ensures the coefficient bank never includes the empty monomial in this argument.

## The plus/minus one seam

For m=2^e-1 the earlier peer theorem gives the minimum n-e+1 when all e dyadic classes occur. Here m=2^e+1 costs one further degree of loss, from the exact affine Frobenius carry Y^q=Y+1. Both moduli admit this natural digit structure even when composite. For e=4 (17) the rank ladder is 1,5,11,15,16; for e=8 (257) it is 1,9,37,93,163,219,247,255,256. The number 163 is an exact mid-ladder cumulative binomial here (through four deletions), not any Heegner-number implication. No inference about the number of Fermat primes is made.

## Independent finite replay

For e=1,...,8 used weights 1,2,...,2^(e-1) plus four further representatives including ± duplicates, and directly formed all relevant products in the cyclic group ring of dimension m. Exact binary elimination of 7,098 deletion products (t<=e) matched the theoretical rank ladders, including m=9,33,65,129 where primality is absent.

Three archive roots: [Frobenius carry grid masks](https://github.com/eliottcassidy2000/math/blob/main/research/rule90_four_cycle_exact_finite_frobenius_lift_counts_20261214.md), [Faulhaber Pascal Mersenne break](https://github.com/eliottcassidy2000/math/commit/7828c2ecba3963bb63f2fba4e7e1d57e8dc437ed), [cyclic Paley disjoint-cycle types](https://github.com/eliottcassidy2000/math/commit/9a5098c5b5103bdc100bf0992a221ce233fb25ac). The shared mechanism is a named dyadic basis preserved under reduction, but with one new affine carry rather than ordinary cyclic wrap.
