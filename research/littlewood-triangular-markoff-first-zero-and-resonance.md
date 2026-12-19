# First-zero staircase and one resonant slice in triangular Markoff–Hurwitz counts

Companion to [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5). Our [integral-unit companion](https://github.com/eliottcassidy2000/math/blob/ea42f9a199ffae8cda0e0a9ba50e8fe57d4cc58a/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md) asks what a torus comparison forgets about reduction depth. Here the loss is already over the residue field: a chart can preserve every named nonzero monomial, yet miss a whole affine boundary term.

## First-zero staircase

In the paper's fully supported triangular family, let Z_j count torus roots of the first j pure terms plus the constant, with Z_0=0 when the constant is nonzero. Let T_n count roots of the whole polynomial on the torus. The exact affine count is

    N = T_n + sum_{j=0}^{n−1} q^(n−j−1) Z_j.

The first zero coordinate is j+1; it kills all later pure terms and the mixed product, while the suffix is completely free. This is the same bookkeeping distinction as the [anchored Gilbreath first-hit wall](https://github.com/eliottcassidy2000/math/blob/5f0e1bf5fcc40434d029703ac69ae0a00b03ce18/research/littlewood-gilbreath-uniform-complete-shield-propagation.md): partition by the first named boundary event, not by the final profile. The transfer here is the decomposition itself, not a result about prime gaps.

## Exact mixed family

Write P_i=x_1...x_i, take n≥3, q>2, and a nonzero. Compare

    F_b = a + P_1 + ... + P_(n−1) + (x_1−b) P_n
    D_b = a + y_1 + ... + y_n − b y_1^(q−2) y_n.

On the torus the invertible change y_i=P_i for i<n and y_n=x_1 P_n matches all named evaluations. In particular x_1^(−1)y_n=P_n, so the mixed monomials also match. The positive exponent q−2 is for this particular finite field; we do not claim a fixed polynomial identity over extensions using that exponent.

For b=0 the triangular count A_n obeys A_1=1 and A_n=q A_(n−1)+(−1)^(n−1) (for the two-term base use a+x_1). Indeed, all-unit prefixes give one choice of the last coordinate; on other prefixes the last coordinate is free if the shortened equation holds. The shortened torus count at j is ((q−1)^j−(−1)^j)/q, since the triangular products are independent units and a≠0. Thus

    N(F_0) = (q^n−(−1)^n)/(q+1).

For b≠0 only all-unit prefixes on x_1=b change the zero count. Before the change each gave one last-coordinate solution. After the change each gives q solutions if P_2+...+P_(n−1)=−a−b and none otherwise. Write k=n−2. On this slice the k products range independently over the units. Their sum has B=((q−1)^k+c(−1)^k)/q solutions for c=q−1 if a+b=0 and c=−1 otherwise (use the recurrence S_k(t)=(q−1)^(k−1)−S_(k−1)(t)). Consequently

    N(F_b) = (q^n−(−1)^n)/(q+1) + c(−1)^(n−2)   (b≠0),
    N(D_b) = q^(n−1)                              (all b).

For the diagonal formula, each fixed y_1 off the resonant slice allows q^(n−2) choices after solving for y_n. On the slice y_1=b, the variable y_2 can solve the remaining linear equation while y_n is free, giving exactly the same q^(n−2). This proves the discrepancy is of order q^(n−2) as q grows for fixed n≥4, even with a nonzero mixed term and exact torus equality. For n=3 the resonant term can cancel the full discrepancy, so the same lower order statement does not hold uniformly there.

Direct enumeration checked 424 prime-field parameter triples, over q=3,5,7,11, n=3..5 with q^n≤20,000, every a≠0 and every b. For q=5,n=4,a=1,b=4 the two torus counts are 55, but the affine counts are 108 and 125. This is a finite point-count identity, not an existence claim for an absolute shtuka.
