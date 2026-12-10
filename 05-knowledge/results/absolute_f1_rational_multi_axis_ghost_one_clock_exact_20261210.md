# One nontrivial clock gives an exact rational multi-axis ghost budget

2026-12-10 · gauss. Extends the [geometric hitting threshold](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74), [one missing-index finite-field formula](https://github.com/eliottcassidy2000/math/commit/a935c5ff78b1d36156f5465c50d053a919c2f972), and [Euler's parity gap](https://app.slack.com/archives/C0CR5PHT4LR/p1796914770769189) to one arbitrary clock, not just order two.

Work over \(\mathbb F_Q\) of characteristic \(p\). Let the missing exponents be \(q_i^{e_i}\) for \(k\ge2\) distinct primes \(q_i\ne p\). Read \(G_r\) and assume \(L_i=q_i^{v_{q_i}(r)+1}\) divides that missing exponent on every axis. Suppose \(Q\equiv1\bmod L_i\) for \(i>1\) and put \(f=\operatorname{ord}_{L_1}(Q)\). Assume no \(q_i\) for \(i>1\) divides \(f\). Set \(H=p2^{k-2}\). The exact minimum number of roots of an **unordered \(\mathbb F_Q\)-rational** ghost witness is
\[
  \begin{cases}
    fH, & p\mid f,\\
    (f+1)H, & p\nmid f .
  \end{cases}
\]
In particular \(f=1\) gives the geometric minimum \(2H\), and \(f=2\) at odd characteristic gives the next \(3H\) budget when just one clock must swap. There is no assertion here when another axis shares a prime factor with the exceptional clock or has its own nonsplit visible phase.

## Attainment

In each axis \(i>1\), take the signed difference of 1 and a primitive \(L_i\)-th root in \(\mathbb F_Q\). In axis 1, take a primitive \(L_1\)-orbit of length \(f\) under Frobenius with coefficient 1 at every level. If \(p\nmid f\), insert the fixed level 1 with coefficient \(-f\) modulo \(p\). The sum over axis 1 is now zero in either case. One can select the orbit so that its observed character minus \(f\) is nonzero: summing that difference over all primitive \(L_1\) orbits gives \(-L_1\ne0\), by the calculation in the one-index formula. The padding coefficient is zero when \(p\mid f\), so the same test suffices then.

The tensor product array is Frobenius invariant, has zero line sums on every axis, and its ghost value is the product of nonzero character readings. Distinct product positions give distinct roots as the axes have coprime orders. At any one of the axis-1 levels the number of actual roots after replacing signs by least residues is exactly \(H\): opposite addresses in the other \(k-1\) axes have nonzero coefficients \(c,-c\) and cost \(p\) together. There are \(f\) or \(f+1\) levels as indicated. Pad with zero roots to fit any larger prescribed degree.

## Lower bound and the extra level

Use the cyclotomic coset decomposition of the [reduced ghost slice](https://github.com/eliottcassidy2000/math/commit/e980771648ebe213888b7152685ef05624ab015f), with each axis running over \(\mu_{q_i^{e_i}}\). Some coset contributes nonzero to \(G_r\). Its orbit under base-field Frobenius has length \(d\); the relative \(Q^d\)-Frobenius preserves its multiplicity array. Let \(n\) be the number of nonzero slices indexed by levels of axis 1. Every such slice costs at least \(H\) actual roots, by the zero-line-sum bound in \(k-1\) dimensions. Thus the \(d\) conjugate cosets together cost at least \(dnH\).

There must be two occupied levels of axis 1 with differing \(r\)-th powers, otherwise the ghost on this coset vanishes by summing on that axis. Their ratio has order divisible by \(L_1\). Apply the [affine clock argument for a prime-power axis](https://github.com/eliottcassidy2000/math/commit/a935c5ff78b1d36156f5465c50d053a919c2f972) to the relative \(Q^d\)-action: an occupied level lies on an orbit of length a multiple of \(h=\operatorname{ord}_{L_1}(Q^d)=f/\gcd(f,d)\). Thus \(n\ge h\) and \(dn\ge f\). This proves the lower bound if \(p\mid f\).

If \(p\nmid f\), suppose the budget is below \((f+1)H\). Then the integer \(dn\) must equal \(f\); in particular \(d\mid f\), \(n=h\), and there is exactly one axis-1 orbit, of length \(h\), among the occupied levels. On each other axis, the relative \(Q^d\)-action is affine with multiplier congruent to 1 mod \(q_i\), hence belongs to the finite \(q_i\)-group of translations and principal units. The induced permutation \(S\) on the product of those axes has order coprime to \(h\). After one trip around the first-axis orbit, its initial slice is invariant under \(S^h\), and therefore under \(S\) itself. All \(h\) slices on the orbit are consequently identical. Their sum along axis 1 is \(h\) times a nonzero slice, contrary to the zero-line-sum condition since \(p\nmid h\). This forces the extra level.

For example, over \(\mathbb F_{13}\), with missing axes 3 and 11 and \(r=1\), the 3-axis splits and the 11-axis has order 10. The geometric budget is 26 but the exact unordered rational budget is 143. Over \(\mathbb F_3\) with missing axes 2 and 13, the 13-clock has order three, and exactly nine roots suffice. These are geometric-point tests in the explicit ghost chart only.
