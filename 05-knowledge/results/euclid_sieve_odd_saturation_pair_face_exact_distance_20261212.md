# Odd top saturation has a faster, exact pair-face stability law

The [even quartic law](https://github.com/eliottcassidy2000/math/commit/3acf3aff6d46deb6f6bc4e79cd5e48575b090f68) permits second-order pair displacements under fourth-order deficit cost. Odd top saturation is different: within its marked set, the pair cut polytope absorbs all second-order displacements. The first possible excess is third order. This extends the [quintic pentagonal stability](https://github.com/eliottcassidy2000/math/commit/a015ddf5491b40c159dd6a284ae7aac0142a86ef) from one inequality to the exact worst distance from the whole internal pair face.

Use the same fixed bank model and r shared exterior sites as the saturation results, with odd r>=3 and target set R of r bits. Ignore pairs that include a bit outside R. Let F be the saturated pair face on R in the usual Walsh coefficient coordinates; let delta bound the deficit from either signed top maximum. Write A=(r−1)!/2^r, beta=2/(r−1). Then in the closure of attainable coefficient vectors,
\[
 \sup_{\text{deficit}\le\delta}\operatorname{dist}_\infty(c_{\mathrm{pair},R},F)
 \sim \frac{(r-2)(r-1)}{8}\,A^{-\beta}\,
              \frac{\delta^\beta}{(\log(1/\delta))^{1-\beta}} .
\]
For quintic saturation the sharp leading constant in this norm is sqrt(3). At cubic saturation the displayed scale is linear with leading constant 1.

## The local repair uses the full cut polytope

For any large prime p, write x=p-m-r. The saturated local pair coefficient magnitude is
\[
 b_p=E f(x+U),\quad U\sim \mathrm{Bin}(r-2,1/2),\qquad
 f(t)=-\tfrac14\Delta^2\log t.
\]
Its pair vector equals b_p times a signed cut vertex, with a uniform overall minus sign from the log. Since r is odd, reversing all signs flips the top orientation product but preserves the pair vector. Either top sign therefore allows the full pair cut polytope. In particular a losing full hit costs top budget but already lies exactly on the local pair face.

For a partial pattern, retain only the effective matched bits in R: matching both alternatives of a bit contributes a constant, not an effective bit. The sign vector on this subset gives a cut pattern on its internal edges and zero on remaining edges. This pattern lies in the full cut polytope by taking all missing spins independent and fair; a global sign reversal may then enforce the top parity without changing pairs. Its actual coefficient magnitude on each of the present pairs is a single common f-average, because per bit the response adds either 0 or 1. That average is at most f(x): the p minus occupancy baseline is at least x, and f is positive decreasing. Therefore every partial pattern can be repaired into the local face with infinity-norm error at most
\[
 f(x)-b_p=\frac{r-2}{4p^3}(1+O(1/p)).
\]
If its magnitude is below b_p, interpolate with the zero vector in the cut polytope and pay no error. The expansion follows from f'(t)~−1/(2t^3) and E U=(r−2)/2. A partial top pattern has deficit a_p~A p^-r, no matter how many other bits it hits. These local repairs sum to a point of F. Hence the upper bound optimizes a prime knapsack with cost A p^-r and payoff [(r−2)/4]p^-3. For r>3 use the same far-tail threshold inequality as in the even result. At r=3 the leading ratios are constant, and the same calculation follows by simple summation. In both cases choose T with delta~A T^(1-r)/((r−1)log T) and use the prime tail of p^-3. Only p tending to infinity can be partial at vanishing delta.

## A coordinate face attains the distance

Choose one pair ij within R. At every small prime up to T, use a winning full hit oriented to maximize c_ij on the face. Above T hit only the two chosen optional marks, with the required orientations, and place the remaining r−2 exterior sites at fresh distinct residues outside the whole bank. This last condition is essential: it retains the baseline x rather than enlarging it by collisions with common marks. The pair magnitude is now exactly f(x), and the top coefficient is zero. Other primes may be neutralized as usual. Finite CRT prescriptions and absolute tail summability realize this limiting vector. The excess over the coordinate maximum of F is exactly sum_(p>T)[f(x)-b_p], equal to the upper asymptotic. Infinity-norm distance cannot be smaller than this excess.

This theorem projects to pairs internal to the saturated marked set. Pairs with unmarked bits can already escape at second order. The claim concerns arithmetic weights of fixed finite pattern banks, not actual prime occurrences.
