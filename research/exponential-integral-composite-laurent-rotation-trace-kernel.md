# Exact pole-trace kernel under a power of the reciprocal Laurent map

The [two-pole trace test](./exponential-integral-laurent-two-pole-local-trace.md) and [gcd and branch instability](./exponential-integral-two-pole-gate-gcd-and-branch-instability.md) plan for different failures. Here is a non-binomial family with many colliding critical values in which the complete trace kernel can still be read exactly.

Let q(x)=(x^d+x^(-d))^k, d,k≥1, and consider Laurent primitives supported on -dk<j<dk. Ignore constants. The kernel of the local trace gate has a basis:
* every x^j with d not dividing j;
* x^(dj)+x^(-dj) for 1≤j<k;
* if k is even, also x^(dj)−x^(-dj) for odd 1≤j<k.

Its dimension is 2k(d−1)+(k−1)+[2|k]k/2. In particular at the same pole order 12, (d,k)=(4,3) retains 20 directions, whereas (3,4) retains 21. The symmetric binomial retains 22; a generic full-rank perturbation can retain none. The gate measures branch identifications, not just the pair of pole orders.

## Proof

Put y=x^d and w=y+y^(-1). Summing over the d roots in each y-fiber kills the nonmultiples of d and multiplies the remaining terms by d. For the pole-infinity cluster at large t, the remaining branches are obtained by w=ζ^i W, W^k=t, using y(w)=(w+sqrt(w²−4))/2 with y(w)~w at infinity. Thus the gate is constancy of the sum of the primitive evaluations over these k rotations. As usual, the residue theorem transfers constancy to the cluster at zero.

The sum y^j+y^(-j) is a polynomial in w of degree j<k, so its rotational sum is constant. The antisymmetric quantities are y^j−y^(-j)=sqrt(w²−4) U_(j−1)(w/2), where U is the polynomial given by the recurrence U_(n+1)(w/2)=w U_n(w/2)−U_(n−1)(w/2), starting with 1,w. The selected branch at infinity satisfies y(−w)=−y(w). When k is even this cancels every odd-j antisymmetric quantity in antipodal rotation pairs.

For necessity, consider analytic continuation of the rotational sum in W around W=2. If k is odd, only the term at w=W branches at that point, so a constant trace forces its entire antisymmetric contribution to vanish. Those functions are linearly independent, since after removing sqrt(W²−4) the polynomials have distinct degrees. If k is even, the only two branching terms are w=W and w=−W. By the branch choice they add on even j and cancel on odd j. Consequently the even-j antisymmetric contribution must vanish by the same polynomial argument. No other relations remain. This proves the dimension and identifies the directions surviving before any choice of contour.
