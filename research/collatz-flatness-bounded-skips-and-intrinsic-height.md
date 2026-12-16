# Flatness survives bounded shortcuts, but normalization matters

The [intrinsic parity-height obstruction](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/research/collatz-horned-towers-marked-height-descent.md) implies that, for **one-step** monotonicity, the constant boundary hypothesis of the [transverse flatness theorem](https://github.com/eliottcassidy2000/math/blob/d0913fd6dfbf112f8458b80a89bf3b9f6686f0bd/research/collatz-marked-infinity-forces-flat-smooth-descent.md) follows automatically: take n→z with n→∞ in the descent inequality, then subtract the intrinsic boundary constant. The nonpositive approach to that constant is still a separate hypothesis.

**Bounded variable jumps.** Suppose instead that each sufficiently large n allows v(T^j n)≤v(n) at some 1≤j≤K, where v(n)=F(n,1/n), F(z,0)=0 and v(n)≤0. The same flatness conclusion holds. In fact we only need, for each z eventually mapping to −1, some sequence of arbitrarily large positive n→z with bounded allowed positive jumps (the bound may depend on z). For the first possible coefficient b≥0 of order r, take a subsequence with one fixed j. The same uniform Taylor expansion gives
\[
 b(T^j z) ge b(z)\prod_{i=0}^{j-1}\lambda(T^iz)^r .
\]
All factors are positive. At −1 the product is (3/2)^(jr), forcing b(−1)=0. For a backward address at depth d, T^j z either reaches −1 or is at a strictly smaller depth. Induction on d and density kill the jet everywhere. Repeat order by order. This is a restriction on the allowed jump operation for a certificate, not a claim that all actual first crossing clocks are bounded.

**Why zero boundary cannot simply be dropped for variable jumps.** On the parity shift, let h be one on words beginning 01 and zero elsewhere. It is continuous and nonconstant. Whenever h is zero, at least one of the next two iterates has h zero, because 01 cannot occur at consecutive positions; when h is one, any jump is nonincreasing. Thus the one-step boundary constancy result does not transfer to variable skips. A possible proof using variable shortcuts either has to control the boundary trace separately or use it nontrivially.
