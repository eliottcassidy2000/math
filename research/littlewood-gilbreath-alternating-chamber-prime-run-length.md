# A prime-run bound for strict alternating Krawtchouk chambers

The [translated Krawtchouk chamber](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) works on an infinite rational tape. On actual odd primes, even the first part of its sign pattern has an arithmetic cost. Fix r≥2: assume ordinary forward differences through order r−1 are positive, the signed r-th differences alternate strictly in sign, and their magnitudes are strictly decreasing. We do **not** need the signs at later depths to stay fixed.

If the chamber occupies L full gaps, then its largest gap is Ω_r(L^(r−1)), and its full span is Ω_r(L^r). Consequently:
- with a maximum gap G, it occupies O_r(G^(1/(r−1))) gaps;
- under a Cramér-scale gap cap near X this is O_r((log X)^(2/(r−1)));
- **without a maximal-gap assumption**, among prime starts in [X,2X], the fraction admitting such a chamber of at least L gaps is O_r(log X / L^(r−1)) for 1≪L≤X/(10 log X).

These are bounds for a specific sign-chamber class in the actual prime sequence, not uniform estimates for arbitrary parity or divisibility runs or for the fixed prime-2 wall.

## The integer condition that a rational tape avoids

Let g_i be the positive **half-gaps**, k=r−2 and u_i=Δ^k g_i over its n=L−k available sites. Then u is positive integral, and Δu_i=(−1)^(i+ε)h_i with h_i positive strictly decreasing integers. In particular,
```
u_(i+2)−u_i = (−1)^(i+ε)(h_i−h_(i+1)).
```
Thus one parity of u increases by at least one per pair, and the other decreases by at least one. As both parities stay positive, u_i is at least about n/8 throughout the middle half of its indices (on the increasing parity count from the left, on the decreasing parity count from the right). Quantitatively take a=ceil(n/4), b=floor(3n/4), T=b−a+1, and M=floor(n/8), with n sufficiently large.

The lower differences Δ^j g, 0≤j<k, are nonnegative at a. Newton's repeated-summation formula, or k successive sums of the lower bound Δ^k g≥M on [a,b], gives
```
g_(a+j) ≥ M binom(j,k)   (k≤j≤T+k−1).
```
Hence some half-gap is at least M binom(T+k−1,k), and the full span is at least 2M binom(T+k,k+1). For k=0 this simply sums the middle block of u. This proves both exponents.

For the density bound, slide the length-L window over the primes starting in [X,2X]. With L≤X/(10 log X) all successors used lie below 3X for large X by the prime number theorem. Each full gap participates in at most L windows, so the total span is at most 2LX. Divide by the span lower bound and the number of prime starts, asymptotic to X/log X. A longer chamber implies the stated length-L prefix also has the pattern.

## Sharp exponents in the relaxed integer model

For n sites of u, take u_0=1 and Δu_i=(−1)^i(n−i) for 0≤i<n−1. Then u stays positive with size O(n). Take k successive discrete primitives with initial value 1 at each step to produce positive integral half-gaps g of length n+k. These have g_i=O_r(L^(r−1)) and span O_r(L^r), and satisfy precisely the early signs and decreasing-magnitude conditions used above. This says neither that they are prime gaps nor that all the later folds remain strict. It separates the transfer's sharp arithmetic cost from the stronger question of realizing the full rational chamber on actual primes.
