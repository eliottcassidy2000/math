# A sharp-looking upper barrier for universal fractional guard caps

The [finite diffuse-packet theorem](https://github.com/eliottcassidy2000/math/commit/0149658db61d248260a5b16931811da0b48f3df7) gives a sufficient max-weight cap for fractional r-guards on k-sets. The [sharp 1/4 pair/triple theorem](https://github.com/eliottcassidy2000/math/commit/f19ac8ed939d1b4dad7e04359e84b78eaf997766) attains a stronger obstruction than saturation of just one vertex. Here is the corresponding upper barrier at every rank:
```
universal cap on max weight / packet mass ≤ 1/(k+r−1)     (2≤r<k).
```
In particular, no universal cap above 1/6 works for triple guards on four-prime rows, even though the examples can be arbitrarily close to uniform weights. This does not prove sufficiency at the barrier for general r,k.

Normalize the packet's weights to sum to one. Equality with the constant fractional bill e_r/binom(k,r) is equivalent by LP duality to assigning nonnegative prices y_T to k-sets with each r-set A saturated: Σ_(T containing A) y_T=∏_(i in A)w_i. Shorter guards can be replaced by their r-extensions for a physical packet of total reciprocal weight ≤1, so they do not change this criterion after restoring the scale.

Take n=k+r−1 elements in two groups of sizes r and k−1, with constant weights a≠b within the two groups. If saturation were possible, it would be possible after symmetrizing prices within groups. Reindex the prices by the omitted (r−1)-set and write u_j for the price when that omitted set has j first-group elements.

For an r-set A the sum of all prices of its containing k-sets depends on how many first-group elements lie in the complement of A, say x. That complement has k−1 elements. Its possible x are all integers from 0 to r, since both groups have at least r elements. The saturation equation is
```
Σ_(j=0)^(r−1) binom(x,j) binom(k−1−x,r−1−j) u_j = a^(r−x) b^x .
```
The left side is a polynomial of degree at most r−1 in x. Its r-th forward difference vanishes, whereas that of the right side at x=0 is (b−a)^r. Thus no real symmetrized prices exist, even before nonnegativity. By choosing a,b distinct and arbitrarily close to 1/n we rule out every larger cap.

**Prime realization.** In fixed dimension the right-hand sides admitting real incidence prices lie in a closed linear subspace, so the obstruction persists throughout an open neighborhood of this two-weight packet. Choose the desired number of distinct primes in each of two thin, disjoint fixed-relative-width intervals at large scale, whose reciprocal ratio approaches a:b. The prime number theorem supplies them, their total reciprocal mass is at most one, and after normalization the weights lie in that open neighborhood. The obstruction is thus present for actual prime weights, not just repeated reals.

The omitted-set view identifies what fails: the r-th mixed contrast of a product of vertex weights cannot be supplied by any (r−1)-mark price table.
