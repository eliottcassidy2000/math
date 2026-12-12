# The sharp return loss for each fixed Fermat prime in a Mersenne tower

**Proved.** Fix one of \(p=3,5,17,257,65537\). In a weakly correlated signed completion clock of length \(k=2^d-1\) with d running through powers of two, the least asymptotic fraction of labels changed by the actual \(p\)-power read is
\[
 \delta_p=
 \begin{cases}
  1/4,&p=3,\\[2pt]
  (p-\sqrt{p-1})/(2p),&p=5,17,257,65537.
 \end{cases}
\]
Each value is attained by a nested tower whose old marked tournaments remain induced, whose doubling returns fix the labels, and whose full k comparisons still give the Gumbel law. In particular fifth powers can reach \(3/10\) rather than the near-half change of the trace construction. The constructions are **separate for each p**. They do not establish simultaneous optimality for all five powers on one tower, or an absolute shtuka.

This extends [Fermat's sharp cubing construction](https://github.com/eliottcassidy2000/math/commit/bb62f439a372c3b19dbe1f358d9ad96090abe251) and contrasts with the [fixed-power independence of the binary trace tower](https://github.com/eliottcassidy2000/math/commit/2d9fa7952bc03968463a79df9ea523c06b859cc2).

## Lower bound from the entire kernel-shift bank

For sufficiently large powers of two d, \(k=pM\) with \(p\nmid M\). Indeed \(p=2^{2^j}+1\) first divides the factor \(2^{2^j}+1\) of the product for \(2^d-1\), and later factors are 2 mod p. Work in the periodic parity gauge and label by \((x,t)\in\mathbb Z/M\times\mathbb Z/p\), so the actual \(p\)-power map is \((x,t)\mapsto(px,0)\). On fiber x let \(\ell_x\) be the minority count. Comparing with any single output sign at that fiber costs at least \(\ell_x\) errors.

Let \(C(r)\) be the global periodic autocorrelation at shift r. Summing over the nonzero shifts inside this kernel gives
\[
 \sum_{v\ne0} C(0,v)=\sum_x\big[(p-2\ell_x)^2-p\big].
\]
The weak-correlation condition implies the fiber-average of \(f(\ell)=\ell(p-\ell)\) is \(p(p-1)/4+o(1)\). For \(0\le\ell\le(p-1)/2\) the values of f are strictly increasing and concave, so the piecewise-linear inverse interpolant is convex. Jensen implies the least possible fiber-average minority count is the inverse interpolant at \(p(p-1)/4\), up to \(o(1)\). The minimizing distribution mixes the two adjacent integers around \((p-\sqrt p)/2\) with exactly that mean of f. For p=3 it mixes 0 and 1 with mean \(3/4\). For the other Fermat primes, \(\sqrt{p-1}\) is an even integer. The two integers surrounding \(L=(p-\sqrt{p-1})/2\) have mean L and mean f equal to \(f(L)-1/4=p(p-1)/4\). Dividing by p proves the lower bounds, including against any binary reader of the returned address.

## Attainment by the actual, not privileged, reader

For p≥5 fix an independent fair sign \(z_x\) on each doubling orbit of \(\mathbb Z/M\). On a full orbit choose a representative x. The slot t=0 is prescribed to be \(z_x\), while the required fiber majority is \(z_{px}\). Independently choose either optimal minority cardinality, each with probability one half. Both are at least one, so we can require the minority set to contain 0 exactly when \(z_x\ne z_{px}\); choose the remaining minority positions uniformly among the nonzero slots of that fiber. Transport the result by doubling along the full orbit. The order of doubling modulo p divides d, so the transport closes. On short orbits choose all p signs equal to \(z_x\). For p=3 use the preceding construction. At all full orbits the actual returned sign \(z_{px}\) is the majority; neither a new sign on the image nor a separate decoding permission was used.

The distribution inside a full fiber is invariant under multiplication of t by a nonzero scalar, since the constraint distinguishes only t=0. Thus its expected autocorrelation is the same at every nonzero kernel shift. Their sum is zero by the chosen mean of f, so the expectation at each of those shifts is zero on every full fiber, regardless of the orbit signs. Short fibers affect only \(O_p(\sqrt{k})\) slots. The same random choice gives expected true defect \(\delta_pk+O_p(\sqrt{k})\).

For a shift with nonzero base component u, compare the two seed sets attached to \(x,px\) and \(x+u,p(x+u)\). Whenever their doubling orbits are disjoint the signs are independent and centered (global reversal of the local fair sign variables reverses the output). Coincidence requires a congruence whose nonzero coefficient is, up to a unit, \(2^j-1\), \(p2^j-1\), or \(2^j-p\). For \(j\le d/2\) its magnitude is \(O_p(2^{d/2})\); for larger j multiply by \(2^{d-j}\) modulo M to get the same gcd bound. The only identically zero coefficient arises from \(j=0\) and equal multipliers, where the nonzero shift u makes the congruence impossible. Thus uniformly in the shift there are \(O_p(d\sqrt k)\) exceptional base points. The same fixed-p short-orbit bound follows because a proper period divides d/2.

Each independent orbit seed changes at most \(O_p(d)\) slots, since multiplication by p is a permutation of the base. Each return-address label has at most p preimages. Bounded differences and a union bound over the k correlations and the actual return defect therefore yield a realization with all correlations \(O_p(d\sqrt{k\log k})\) and error \(\delta_pk+O_p(d\sqrt{k\log k})\). Finally overwrite the embedded preceding level's \(O(\sqrt k)\) labels, as in the original trace and cube towers. This preserves doubling invariance and induced restriction, and changes correlations and return errors by \(O_p(\sqrt k)\). The resulting normalized correlations are still \(O_p(k^{-1/2}\log^{3/2}k)\), putting the entire clock within the [full-phase Gumbel anchor criterion](https://github.com/eliottcassidy2000/math/commit/d80e0d3d433825d29d5968b66103c5abdf259d7c).

No finite-order estimate about a single observed trace coloring is being generalized here. The lower bound depends only on weak correlations, and the construction supplies a different compatible coloring for each marked \(p\)-return.
