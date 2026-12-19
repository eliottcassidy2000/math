# Exact forced small-prime discard in consecutive r-full blocks

The [385-full three-channel example](https://github.com/eliottcassidy2000/math/blob/8308f7c8823eae765266734b5d0c438c7856283e/research/erdos-higher-full-coupled-remainder-covering-triangle.md) allows arbitrary width in the comparison LP. But even before support restrictions, a block of width four cannot have unit discarded cofactors: one of the two even sites has valuation exactly one. Here is the sharp all-width generalization **for the singleton discard**, not for the full product.

At a prime p, a site of valuation v contributes v if v<r, zero otherwise: valuations at least r are retained in full. Write k=Q p^r+L, 0≤L<p^r. The exact minimum over starts of the summed discarded p-exponent over k consecutive sites is
```
m(p,r,k) = Q Σ_(j=1)^(r−1) (p^(r−j)−1)
           + Σ_(j=1)^(r−1) max(0, floor(L/p^j)−1).
```
There is one phase modulo p^r achieving all the small valuation-layer minima simultaneously. For every k and r≥2, the product of the singleton discarded cofactors is thus divisible by ∏_(p≤k) p^m(p,r,k). Every prescribed finite bank of primes, including all p≤k, simultaneously attains its displayed minima on a nonempty set of CRT classes. This does not say that no additional larger primes are discarded.

For r≥4 and widths k=1 through 9 the forced primorial-weighted factors are
```
1, 1, 1, 2, 2, 12, 12, 48, 144.
```
(The width-seven entry is 12 because the first forced 5 does not arrive until width 10.) Thus a genuine consecutive 385-full triple has no forced small-prime discard in this calculation; width four already needs discard 2, regardless of which channels pay the LP. This does not address actual realization at width three or beyond.

## One marked phase attains all layer bounds

Discard is periodic modulo p^r, so remove Q complete periods. In one full period the contribution from the j-th layer is the number of multiples of p^j other than zero, namely p^(r−j)−1.

For the remaining L sites, count the multiples of p^j that are not multiples of p^r, for each j<r. There are at least floor(L/p^j) multiples of p^j and at most one multiple of p^r, giving the stated nonnegative lower bound. If L>0, let t=floor(log_p L) and place the interval from 1−p^t through L−p^t around zero. For j≤t the left length is p^t−1 and the right length is L−p^t. Their floor counts sum to floor(L/p^j)−1. For j>t the largest absolute endpoint is less than p^j, so no term other than the retained zero is counted. A large positive translate by a multiple of p^r gives a genuine positive start with the same discarded profile. Apply CRT to combine these marks.

The corresponding block-product discard at a **single prime** has minimum zero regardless of k: shift a site onto a multiple of p^r so the whole product exponent is retained. So the lower bound is a statement about how the burden is spread across named sites, not the discard at an unlabeled block. This is the difference tracked by the [exact local block conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md). The [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) card suggests keeping a full-period charge apart from the marked remainder; the [dominant monomial local/gluing example](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/dominant-monomial-squareclasses) explains why a finite-bank CRT realization is weaker than a genuine global coefficient pattern.

Independent replay: for p in {2,3,5,7}, r=2 through 6 with p^r≤16000, enumerate the exact valuation word on one period, slide the residual window through every phase, and compare the minimum including full periods. Checked 4486 triples (p,r,k), with k≤min(512,2 p^r+4).
