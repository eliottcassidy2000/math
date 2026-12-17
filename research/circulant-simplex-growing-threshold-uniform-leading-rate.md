# The cyclic simplex alias exponent, uniformly for growing fiber thresholds

The [fixed-threshold rate theorem](https://github.com/eliottcassidy2000/math/blob/498bec5f936e20718337fd60501e2fa7476edbd5/research/circulant-prime-power-large-fiber-leading-rate-shell-tail.md) gives the cost of the r cheapest shells when r is fixed. The rate law survives for a growing threshold, with error small enough to distinguish adjacent thresholds.

Fix an odd prime p and let n=p^e, S=√(n log n), A=(p−1)log(2)/2 and B=(p−1)/(8p), as in that theorem. Let Q_r be the probability that the metric fiber of a uniformly chosen labelled cyclic chart contains at least 2^(r+1) charts. **Uniformly for 1≤r≤(1/10)log_p e**, one has
```
−log Q_r = Σ of the r smallest (A L + B S²/L), L∈{1,p,…,p^(e−1)}, plus o_p(S).
```
In particular Q_(r+1)/Q_r≤exp(−(2√(AB)−o_p(1))S) whenever both thresholds are in the range. The same nearest-shell oscillation remains in the main term. The error here is additive o(S), not just small relative to the growing exponent.

## Uniformizing the window and the ranks

Use t₀=(e−log_p e)/2, w=(log_p e)/10, a=floor(t₀−w), b=ceil(t₀+w). Every shell t≤a joins the last shell except on an event bounded by the probability of a missing edge t—e, whose negative log is Ω_p(p^(e−t))≥Ω_p(S e^0.1). Every shell t≥b (other than e itself) joins the first shell except with negative log Ω_p(p^t(e−t+1))≥Ω_p(S e^0.1); for the last few levels the same inequality follows from the exponential p^t factor. The first and final shells also join. The union over O(e) levels has negligible probability compared with the candidate r-shell cost O_p(S e^0.05): this follows by summing a geometric progression of the r closest lattice depths, where the most distant lies at r/2+O_p(1) from the optimal continuous depth. Those r depths lie inside the window.

If the fiber meets the threshold, choose r named shells J outside the main component, all in (a,b). Use the same incoming and outgoing constraints as in the fixed-threshold theorem. The rank of joint incoming ties at t∈J on the early shells is
```
D=(p−1)/2 · Σ_(t∈J) (p^(t−1) − p^(t−1−a)).
```
The rank identity is unchanged: the constraints at each named level generate the contrast spaces between its children, and distinct levels are orthogonal. Even with growing r, the geometric series gives D=O_p(p^b)=O_p(e^0.1 S/e), without a factor r. At the deepest chosen level h, conditioning on all but the D pivot binomial variables bounds the tie probability by (C/√L_h)^D with L_h=p^(e−h). Replacing log L_h by (log n)/2 costs O_p(D log e)=o(S). The early-shell omission in the rank and the level-b cosets kept in the constancy estimate contribute o(S) as well (their parent factors are exponentially smaller than p^b or L_t). Therefore each chosen J costs at least Σ_(t∈J)(A L_t+B S²/L_t)+o(S), uniformly. The choice of J adds O(r log e)=o(S) to the negative log bound.

## Uniform simultaneous-isolation witness

Take the r cheapest depths, a consecutive interval [j,h]. In every earlier noncentral parent at depth j−1 tie all p^r descendant plus counts at depth h; in each selected shell make all root cosets monochromatic. As in the fixed-threshold proof this isolates every selected shell. The new point is a binomial estimate with **no untracked dependence on the number of tied variables**. If q_m(L) is the tie probability for m≥2 independent Binomial(L,1/2) variables, then
```
log q_m(L)=−(m−1)log L/2 + O(m)
```
with an absolute constant. Indeed the largest atom is O(1/√L), bounding the sum of m-th powers above after taking out m−1 factors. On c√L central integers the atoms are at least c'/√L by Stirling's inequalities (adjust constants at bounded L), yielding the lower bound with loss at most a constant to the m-th power.

Here m=p^r. Multiplying the O(m) error by the number O_p(p^j) of tied parents costs O_p(p^h)=o(S); no fixed-r error is being extrapolated. The exact identity (p^r−1)p^(j−1)=(p−1)Σ_(t=j)^h p^(t−1) converts the main tie contribution into the sum of the incoming ranks. Constancy gives the sum of outgoing costs. The same log L_h replacement is o(S), establishing the proposed lower bound on probability. Adjacent thresholds differ by at least 2√(AB)S in the main term, proving the ratio assertion under the stated range. This is a marked simplex probability, not a density statement about primes or a tiling result.
