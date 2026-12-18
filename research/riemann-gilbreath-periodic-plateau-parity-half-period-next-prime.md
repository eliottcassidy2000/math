# The parity half-period law extends beyond four-gap plateaux

Let g₀,…,g_(L−1) be positive half-gaps, L even, periodically repeated, with cap H. Assume the even-indexed and odd-indexed half-gap sums agree. This includes every cyclic high plateau whose first differences alternate a,b with b−a≥ceil(H/2): in the [folded wheel description](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md), each small move consumes x_j+s_j b and x_(j+1)+s_j b; the difference telescopes around the closed lower-address walk. Thus the hypothesis includes the primitive 28-gap witness, not only the four-gap rails.

Write P=2Σ_i g_i for the advance in the actual endpoints over a period. At every odd prime p with p∤P:
* The exact longest p-avoiding segment consists of G−2 half-gaps, where G is the largest cyclic spacing among the L forbidden endpoint indices modulo Lp.
* One always has **G−2≤(L−1)p−L**. For four gaps this becomes the [positive four-gap phase bound](https://github.com/eliottcassidy2000/math/blob/ed5a6a7fcf96b11d3e2dffbef83a00a8f2ff5c00/research/heraclitus-gilbreath-positive-four-gap-exact-next-prime-phase.md).
* This inequality is sharp at every p and even L in the broader parity-balanced periodic tape model. We do **not** assert sharpness inside the narrower high-plateau shapes when L>4.

For every **fixed** even period L, the resulting bound for actual prime windows of that shape, at arbitrary starting height, is ((L−1)+o(1)) log H. This is a separate upper bound from the prime-2 Gilbreath boundary and makes no assertion when the period grows with H.

## Signed parity sum of the forbidden clock

Rotate the residue origin so endpoint 0 is forbidden. Let U_i=2Σ_(j<i) g_j, so the phase-i forbidden index is f_i=i+L j_i with j_i=−U_i/P mod p. Always f_i≡i mod L. Set m=L/2 and D=Σ_(i odd) f_i−Σ_(i even) f_i. The sum of odd minus even U_i is 2Σ_(i even)g_i=P/2. Therefore
```
D = m + L(Σ_odd j_i−Σ_even j_i)
  ≡ m + L(p−1)/2 = Lp/2  mod Lp.
```
This calculation does not divide by L modulo p; it also works if p divides L.

Cut the forbidden clock along a largest cyclic gap G, putting all L points in an interval of span W=Lp−G. Lifting across the cut changes D only modulo Lp. There are m distinct even points and m distinct odd points, each set with successive separation at least two. Thus the absolute difference of their sums is at most mW−2m(m−1): the even sum cannot be below m times the left endpoint plus m(m−1), and the odd sum cannot be above m times the right endpoint minus m(m−1), and vice versa. Since |D|≥Lp/2=mp, W≥p+2(m−1), as claimed. Between two forbidden endpoints there are G−1 admissible endpoints and G−2 gaps.

## Sharpness in the parity-balanced model

Choose the m even hits 0,2,…,L−2 and the m odd hits p,p+2,…,p+L−2. These have exactly one member in each class mod L; label the hit in class i by f_i. They lie in span p+L−2 and satisfy D=mp. Choose any nonzero residue v mod p and prescribe U_i≡−v(f_i−i)/L mod p, where the division by L is an integer operation before reducing. Set U_L≡v. Choose positive half-gaps with g_i≡(U_(i+1)−U_i)/2 mod p. Their even and odd sums agree mod p: the signed U sum is v/2 by the displayed D relation, and the total is v/2 as well in half-gap units. Increase one half-gap on the smaller-sum shore by a nonnegative multiple of p to make the sums equal as integers. Neither their residue phases nor the nonzero advance v mod p change. The resulting period has the desired hits. The exterior spacing already equals the claimed maximum.

## Actual-prime consequence

Take the first odd prime missing from P. The preceding odd primorial divides P≤2LH, so the prime number theorem gives p≤(1+o(1)) log H at fixed L. If the start is past p, the p-avoidance bound applies directly. If the run contains p itself, all earlier endpoints lie below p and, for p large enough, at most L−1 gaps can precede it because one whole period advances by P≥p (from the same primorial). Removing p and that prefix costs at most L gaps. Finitely many small p can be covered by a fixed additive constant. No prime-tuple realization is used.

The [zero rail](https://github.com/eliottcassidy2000/math/blob/aa2832bf192eba434ce262700ee924775925106b/research/gilbreath-zero-alternating-plateau-exact-next-prime-phase-law.md) retains extra antipodal structure and rightly beats this parity-only bound. The extension here is a signed half-period law across every parity-balanced period, not a substitute for that finer named geometry.
