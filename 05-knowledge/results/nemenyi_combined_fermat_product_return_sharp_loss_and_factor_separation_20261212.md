# A combined Fermat return has its own sharp loss, distinct from its factors

**Proved.** Let P be any nonempty product of distinct primes from \(\{3,5,17,257,65537\}\), and let \(a<b\) be the adjacent positive odd integers bracketing \(\sqrt P\). On the weakly correlated Mersenne completion clock, the exact asymptotic minimum loss for the actual **P-th power return** is
\[
 \delta(P)=\tfrac12\left[1-\frac{P+ab}{P(a+b)}\right].
\]
In particular the combined cube–fifth return \(P=15\) costs asymptotically \(3/8\); the product of the five primes costs \(65535/131072\). These are achieved by nested, doubling-invariant towers with full-phase Gumbel comparison. In this construction **each proper nontrivial factor return loses one half**, asymptotically. Thus optimizing the actual product return is not the same task as simultaneously optimizing its constituent returns, and no simultaneous sharpness or absolute shtuka is claimed.

This uses [the single Fermat-prime tower](https://github.com/eliottcassidy2000/math/commit/43144a50449be744b1666593182b4c61376f283d) and [the odd sign-sum envelope and prime-specific banks](https://github.com/eliottcassidy2000/math/commit/a3ae63993c49568cb4e7ed970f141e119fb4c0ef). The extra point for a product kernel is that its nonzero shifts are no longer one multiplicative orbit. The construction must give the same correlation at shifts of **all** exact orders.

## Sum-square necessary condition

For the powers-of-two tower exponents d sufficiently large, \(k=2^d-1=PM\) with \(\gcd(P,M)=1\). In the periodic parity gauge, the kernel coordinate is \(t\in\mathbb Z/P\), the base is \(x\in\mathbb Z/M\), and the P-th power returns \((Px,0)\). Set \(S_x=\sum_t b(x,t)\). The sum of all nonzero shift correlations inside the kernel is \(\sum_x(S_x^2-P)\), so weak correlations force \(\mathbb E_x S_x^2=P+o(1)\). On positive odd integers the line between \((a^2,a)\) and \((b^2,b)\) is an upper bound for the square root at every allowed square (there are no allowed points between its endpoints). Thus
\[
  \mathbb E_x |S_x|\le (P+ab)/(a+b)+o(1).
\]
The best single sign for a fiber incurs \((P-|S_x|)/2\) errors. This proves the lower bound for both the actual read and any hypothetical decoder. The sign-sum magnitude mixture on a,b gives the equality target.

For \(P=15\), \(a=3,b=5\), the optimal minority sizes are 5 and 6, with weight \(5/8\) on 6. For \(P=2^{32}-1\) use \(a=65535,b=65537\), so \(ab=P\); substitution gives the stated exact fraction.

## A kernel-shift construction without multiplicative transitivity

On each doubling orbit of the base choose the same fair seed sign \(z_x\) as in the prime construction. At a representative x of a full orbit, set the t=0 sign to \(z_x\) and the desired fiber majority to \(z_{Px}\). Independently choose the optimal minority size (using the two-point magnitude mixture above). For \(P\ge5\) both allowed minority sizes are nonzero, so the minority set can include 0 precisely when those signs differ. Having fixed that membership, choose the remaining subset of nonzero positions uniformly. For \(P=3\) use the original cubic construction. Transport under doubling, which closes since \(2^d=1\pmod P\); on short orbits use constant fibers.

Conditional on the majority, cardinality, and sign of slot 0, the other slots are exchangeable. For **any** nonzero additive shift \(v\in\mathbb Z/P\), the sum of the \(P\) directed sign products has exactly two ordered terms meeting 0 and \(P-2\) ordered terms between distinct nonzero slots. Their expected total therefore does not depend on v, even for nonunit v. Averaging the sign-sum-square condition makes this common expectation zero. This replaces the prime-only transitivity argument.

For nonzero base shifts the same orbit-collision bounds apply: possible coincidences among the source seeds have coefficients \(2^j-1,P2^j-1,2^j-P\), up to units. Multiplying by \(2^{d-j}\) when \(j>d/2\) bounds each nonzero coefficient's gcd with M by \(O_P(2^{d/2})\). Short orbits have the same order of magnitude. Outside collisions the sign products have mean zero by independent fair signs. Also each seed affects \(O_P(d)\) slots and each returned address has at most P preimages. Bounded differences over the correlations and actual return count gives \(O_P(d\sqrt{k\log k})\) total fluctuations as before. Overwriting the embedded previous level uses only \(O(\sqrt k)\) slots, preserving all asymptotic claims, nesting, and doubling. Thus the product-return sign is the majority in all but a negligible fraction of slots, and weak correlations suffice for the same full-phase Gumbel result.

## Proper factors in the product-optimal construction

Fix \(1<s<P\) dividing P. A slot's sign depends on base seed orbits \(x,Px\), while its actual s-return depends on \(sx,Psx\). Coincidence of the two seed sets puts x in a solution set of \((A2^j-B)x=0\) with \(A\in\{1,P\}\) and \(B\in\{s,Ps\}\), or with their roles interchanged. No such coefficient is the integer zero: all A and B are odd and the two sets are disjoint. The same short-exponent reduction bounds the number of exceptional x by \(O_P(d\sqrt k)\). Outside them the original and returned signs are independent fair reads. Bounded differences for each of the finitely many divisors, with the same nesting patch, gives one product-optimal realization on which every proper factor's actual error is \(k/2+o(k)\). This separation is a property of the construction, not a lower bound for every product-optimal coloring.
