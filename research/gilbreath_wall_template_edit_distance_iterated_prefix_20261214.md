# Fixed-period wall templates miss more than any fixed multiple of log log N

Use the [non-dyadic wall template veto](https://github.com/eliottcassidy2000/math/commit/927b6b84da9c955a2ec628a52dd313484f9bf914). For any fixed period p (dyadic or not), the minimum Hamming distance between the first N+1 prime wall bits and a p-periodic template is ω(log log N). The same holds if a fixed initial prefix is discarded. This is a statement about *wall bits*, not prime-label Hamming distance and not integer wall heights.

Write p=2^k m with m odd, and let B_m be the odd factor in the Pascal-transformed period from the cited theorem. Fix any A>1. If a template agrees throughout wall depths e+1,…,n, its agreement must satisfy
```
n ≤ C_A ( B_m · max(e+2,2^k) )^A.
```
The constants are uniform over templates. Let e_1<…<e_K be its error depths on the prefix being counted, put a fictitious previous error e_0 at the end of the discarded initial prefix (use e_0=0 if not discarding), and put e_(K+1)=N+1. Applying the bound with n=e_(i+1)−1 gives
```
log(e_(i+1)+D) ≤ A log(e_i+D)+C_(A,p)
```
for a fixed D≥2^k+2 enlarged to cover short/vacuous intervals. Iteration gives log(N+D) ≤ C_(A,p,s) A^(K+1). Hence K≥(log log N)/log A−O_(A,p,s)(1), uniformly over templates. Since A>1 was arbitrary, the ratio to log log N tends to infinity. In particular both black and white occur more than K₀ log log N times for every fixed K₀ on all sufficiently long prefixes, even after a fixed truncation.

One can retain growing periods and truncations explicitly by not absorbing B_m into the constant: the same recurrence gives
```
K ≥ [ log log(N+3) − log log(3+(s+2^k+2)B_m) ] / log A − O_A(1).
```
For example the super-loglog conclusion still holds uniformly if log log(3+(s+2^k+2)B_m)=o(log log N). Use e_0=max(0,s−1); the first bit, if ignored, changes the lower bound by at most one. The bound does not give density bounded away from zero and does not exclude a long terminal monochromatic run of subpower-relative length.

The proof iterates on the **same** template at successively shorter prefixes; it does not assume independent errors or that a local mismatching bit persists under future Pascal reads.
