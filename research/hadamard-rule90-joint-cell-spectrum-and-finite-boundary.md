# Rule 90: exact joint cell spectrum and the finite boundary

This refines [the unequal-depth collision law](https://github.com/eliottcassidy2000/math/blob/0f1a05f3a8291516d2b32a83a21a44059cea8c85/research/rule90-strip-joint-anisotropic-collision-factorization.md) from integer moments to the actual multiset of bin masses, and gives the exact finite-strip error at every joint resolution.

Use independent uniform ternary digits (A), with time digit (T=1_{A=1}). Distance is their base-two sum, conditioned to integer part zero. At one place write the incoming carry (c) (from below), outgoing carry (b) (toward the leading end), and distance bit (D). Then c = D XOR T. For fixed outgoing (b), a reported pair ((T,D)) either is impossible, or recovers the input digit and passes (c) to the next less significant place. The decoder is: when T=0, recover A=2b; when T=1, require b=c and recover A=1. Thus decoding a common prefix records exactly the ternary digits and the remaining carry. For fixed leading carry zero there are (3^m) legal paired words of length (m), with terminal carry 0 or 1 occurring ((3^m+1)/2) or ((3^m-1)/2) times, by the transfer matrix `[[2,1],[1,2]]`.

## Limiting spectrum at all resolutions

Every paired prefix of length (h) has mass (3^{-h}): its fixed digits cost (3^{-h}) and its required tail carry has probability (1/2), cancelled by the overall conditioning (1/2). If the time resolution alone goes deeper, the remaining time bits are independent Bernoulli (1/3) even conditional on either carry. Complementing each (A) to (2-A) leaves the whole time word unchanged and swaps the carry. If the distance resolution alone goes deeper, the remaining law is the usual half-strip radius law or its bitwise reflection, according to the recorded carry. In particular **the joint mass multiset consists of (3^h) copies of the longer margin's excess-depth spectrum, scaled by (3^{-h})**; this is a multiset identity, not independence of the labeled coordinates. It yields all real-order moments, every quantile of bin weights, information entropy, and max-box mass without interpolating integer moments.

## Finite width (2^k), both resolutions (m\le k)

The finite rule has bottom carry identically zero, unlike the limiting law. A paired prefix requiring bottom value (b) leaves exactly ((3^{k-m}+(-1)^b)/2) admissible suffix words. The finite masses on the (3^m) limiting cells are therefore
```
(3^(k-m)+1)/(3^k+1)    repeated (3^m+1)/2 times
(3^(k-m)-1)/(3^k+1)    repeated (3^m-1)/2 times.
```
Here spatial reflection doubles every count equally, as in [the finite strip construction](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md). This yields the exact total variation
```
(3^(2m)-1)/(2·3^m·(3^k+1)).
```
For (m=k-j) with fixed (j), the limit is (1/(2\cdot3^j)). In particular each fixed joint depth converges, but at the raw width resolution about half of the limiting legal cells are missing: the missing ones need bottom carry 1. This is a marked boundary effect, not an error in either marginal.

Replay: enumerate all ternary words at (0\le k\le10); iterate `D=2*D+A, T=2*T+(A==1)` and keep `D<2**k`. For each (m\le k) count keys `(D>>(k-m),T>>(k-m))`, compare distinct positive weights with the two specified counts. All 66 spectra checked, over 44,292 retained words across widths.

For the limiting spectrum replay, append both hypothetical bottom carries c=0,1 to each enumerated ternary word, replacing D with D+c before cutting at 2^k, and compare the sorted mass counts for all m,n≤k to the predicted replication. All 204 cases checked for 0≤k≤7.

This concerns the public Rule 90 impulse and does not prove any claim about the stationary Rule 30 center or the prime Gilbreath boundary.

## Exact finite error at unequal resolutions

For width 2^k, write m for time depth and n for radius depth, both at most k. Total variation between the finite and limiting joint distributions is
```
(3^n+1)(1−3^(−m)) / [2(3^k+1)]                 if m≥n,
[3^(n−1)+(2·3^m−1)/3^n] / [2(3^k+1)]          if n>m.
```
For the time-deeper case, a time-zero permits A=0,2 and resets the biased tail carry to fair. Only the all-ones excess can propagate the bias: the positive cells are precisely the (3^n+1)/2 shared words requiring carry zero with that excess. Each contributes (1−3^(−m))/(3^k+1) in positive mass difference. In particular, at n=0 the near-full-resolution boundary remains exponentially faint in the time marginal.

For the radius-deeper case put l=n−m. Given one shared word with carry b, start the row pair (u,v) at (1,0) if b=0 or (0,1) otherwise. Each excess radius bit updates it to (u+v,v) on 0 and (u,u+v) on 1. The final pair counts excess completions with bottom carry 0,1. Write W=u+v and Δ=u−v. The remaining k−n digits contribute the bias 3^(−(k−n)); including the finite half-strip normalization gives the exact signed mass difference [Δ−3^(−n)W]/(3^k+1). Since W≤2^l, positive mass differences are exactly Δ>0. They occur on last bit 0 provided the preceding u is positive.

At depth l the totals Σ|Δ| and ΣΔ are 3^(l−1) and (−1)^b, respectively: each pair of children contributes the parent's u+v to the first, and the difference sums to the previous difference. So ΣΔ on positive cells is (3^(l−1)+(−1)^b)/2. Their total W is (3^l−1)/2 for b=0 and (3^l−3)/2 for b=1: sum u+2v on the previous level and, for b=1, delete the unique u=0 path. Multiplying by the two shared-word counts and adding the positive mass differences gives the second formula. The formulas were independently compared to the finite and fair-bottom histograms in all 204 cases above.

At full radius resolution n=k with even a single time digit missing (m<k), the exact error tends to 1/6 uniformly in m. At m=n=k it instead tends to 1/2. The maximizing test need not reconstruct the hidden tail: on the radius-deeper side a final radius bit and the zero-coordinate exception suffice.
