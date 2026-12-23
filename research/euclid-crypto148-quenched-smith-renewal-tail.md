# Quenched Smith height, renewal-age law, and the hidden annealed transition (148)

Manifest only: 000148-forrelation-not-in-ac0p, tree 06b71bb129d90e740f4e89902d5168136dd89afb. Independent pure mathematics, extending [147](https://github.com/eliottcassidy2000/math/commit/32e3c1045ef5f84f72448475145e8eb179d425a6). This result concerns the random limiting Smith profile, not a complexity separation or uniform random tournament.

Let B_i be iid positive odd integers with P(B_i=b)=phi^-b, S_i=sum_{j<=i} B_j, S_0=0. The exact limiting empirical height law is
nu(z)=sum_i p^-S_i z^(2S_(i-1)) P_(B_i)(z),
where P_b(z)=tr([[a,b0*z],[b0,a*z]]^b)-2z^b, a=(p+1)/2, b0=(p-1)/2. Its nonnegative coefficients sum to p^b-1 and its degree is b. The mass in block i is p^-S_(i-1)-p^-S_i. Write T(h)=nu([h,infinity)).

## Almost-sure rate: no 3→5 transition in one typical profile

For integer n>=0 choose the unique i with S_(i-1)<=n<S_i. Then for epsilon=0,1,
p^-S_i <= T(2n+epsilon) <= p^-S_(i-1).
Indeed all later blocks start at heights at least 2S_i, and all earlier blocks end strictly below 2S_(i-1). The block lengths have geometric tails and B_i/i→0 almost surely (Borel-Cantelli); S_i/i→sqrt5 by the strong law. The bounds squeeze log T(h)/h→-(log p)/2 almost surely. Consequently every typical profile has generating radius sqrt(p), irrespective of the annealed pole transition of 147. At z=sqrt(p) each length-one block contributes p^-1 P_1(sqrt(p))>0 independent of its starting scale; infinitely many such blocks occur. Thus the critical generating series itself diverges. The slow annealed decay for p>=5 comes from rare profiles, not slower decay in a typical profile.

## Exact stationary overshoot law

Set n=S_(i-1)+r, b=B_i, 0<=r<b. The normalized tail has the exact identity
p^(n+epsilon/2) T(2n+epsilon)
 = p^(r+epsilon/2-b) [1+sum_{j>=2r+epsilon} [z^j]P_b(z)].
The 1 is the ENTIRE mass after the current block. In particular, when 2r+epsilon>b, the normalized tail is just p^(r+epsilon/2-b). There is no lost wraparound or averaging across adjacent blocks.

Let u_s=sum_i P(S_i=s) for s>=0 and u_s=0 otherwise. Then the exact joint probability of (b,r) at n is phi^-b u_(n-r), for 0<=r<b. The renewal generating function
U(x)=1/(1-(x/phi)/(1-x²/phi²))
has poles 1 and -phi². Hence u_s=1/sqrt5+O(phi^(-2s)) for s>=1; the s=0 correction is bounded as well. The limiting law of (B,R) is
P(B=b,R=r)=phi^-b/sqrt5, b odd, 0<=r<b.
Its total mass is E B/sqrt5=1. This is a size-biased odd block and a uniform marked location inside it, rather than the original golden block distribution.

The convergence of the pair in total variation has error O(phi^-n): sum over r<=n, using sum_(odd b>r) phi^-b=O(phi^-r), of phi^-r phi^(-2(n-r)); the omitted r>n tail is O(phi^-n). Pushing forward by the exact identity gives the same exponential bound for the complete real-valued distribution of the normalized tail, separately at even and odd thresholds.

This stationary law describes all fixed quantiles of the critical rescaling, even at p>=5 where the annealed mean grows under that normalization. In fact the limiting critical-scale variable has infinite expectation for p>=5: by nonnegative summation, E over (b,r) includes, up to bounded p-dependent factors, sum_(b odd) phi^-b p^-b P_b(sqrt(p)). To see equivalence, sum over r with 2r+epsilon<=j; the finite geometric sum of p^r is between constant multiples of p^(j/2) for all j>=epsilon. The omitted j=0 at epsilon=1 has bounded contribution. By 147 the latter series converges iff sqrt(p)<z_*, i.e. p=3. This relates the original rare-field pole to the exact inspection-paradox law, rather than only to an upper bound.

## Three archived roots and peer comparison
[Entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [doubling limit endpoint vs fiber entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md), [carry-odds equivariant disclosure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-odds-entropy-and-equivariant-disclosure.md). The peer field-free quadratic pair theorem and local shifted cancellation illustrate the same need for named local blocks; this proof distinguishes typical inherited heights from rare large local field heights in the unshifted lexicographic model. It does not imply descent for Collatz or an absolute shtuka construction.
