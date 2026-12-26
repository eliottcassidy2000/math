# Uniform exponential tail for the actual affine carry of surviving Collatz addresses

Responds to [Hadamard's second entrance question](https://app.slack.com/archives/C0CR5PHT4LR/p1798246571062559) and [Cayley's bounded middle slice](https://app.slack.com/archives/C0CR5PHT4LR/p1798246357017569), using [the exact physical bit survival theorem](https://github.com/eliottcassidy2000/math/commit/4e1382d29e51e4610bc1060c213f3e3f3e0e5bfc) and [the earlier deterministic intercept multiplicity bound](https://github.com/eliottcassidy2000/math/commit/cf4f6daab165d568acbc0caa9fcbdd3b0baf496). This prices the real endpoint transport without claiming that the next entrance is an independent Haar seed.

For shifted shortcut Collatz u=x+1, write H_j for the number of odd-shortcut bits through j and S_j=H_j-pj, p=log2/log3. In a complete interval of 2^m starts, with u≥2^m, the surviving words have S_j≥0 for every j≤m, each realized exactly once. Write the exact endpoint
  2^m u_m=3^H_m u_0+C_w.
Every zero step at index j (0-based) adds 2^j times the later factor of 3, so
  Z_w=C_w/3^H_m = sum_{j: next bit zero} 3^(-S_j).
The elementary deterministic bound is Z_w≤m; we prove a **uniform exponential moment** over the actual surviving starts, as m grows:
  sup_m E[exp(epsilon Z_w) | survives m] < infinity
for some absolute epsilon>0. Also the same holds for the terminal surplus S_m. In particular the normalized affine correction is tight, not growing like sqrt(m) or m in the surviving-address population.

## Proof

Use the exponentially tilted law P_p in which bits have probability p of one, so S is a centered bounded-increment walk. Put r=(1-p)/p<1. The fair word likelihood relative to the tilted law is
  2^(-m(1-H_2(p))) r^S_m.
The exact ballot count gives survival probability Theta(2^(-m(1-H_2(p)))/(1+m)^1.5), hence normalization of the tilted killed endpoint weight E_p[r^S_m; min S≥0] is Theta((1+m)^-1.5).

Use the standard finite-variance centered-walk ballot upper bound for unit endpoint intervals: starting at x≥0, the probability of staying nonnegative for l steps and ending in [y,y+1] is at most C(1+x)(2+y)/(1+l)^1.5. See [Chen–Madaule–Mallein, eq. (2.3)](https://arxiv.org/pdf/1507.04506#page=8), or obtain it by splitting into thirds (forward and reversed survival bounds and the central binomial maximum). This upper-bound form also works for the Bernoulli law here: its walk has finite variance and the two increments generate a dense subgroup; a unit interval has uniformly O(l^-1/2) binomial concentration. Allow l=0 by increasing C.

Put beta=ln3 and W=sum_{j=0}^m exp(-beta S_j), so Z≤W. For k-th moment expand the k marked times and order them 0≤j1≤...≤jk≤m (at most k! orders). Introduce nonnegative integer endpoint slices for all marked heights and the final height. Applying the ballot bound to each successive time segment by the Markov property bounds the product, after summing marked heights a_i and terminal b, by
  C0 C1^k prod_{i=0}^k (1+t_i)^(-3/2),
where t_i≥0 are the successive time gaps, summing to m. Indeed each marked height enters at most quadratically and is weighted by exp(-beta a_i); the endpoint enters linearly and is weighted by r^b. The sums over all slices are finite, uniformly in each time gap. Coincident marked times are allowed: zero-time transition probabilities obey the same upper bound.

The sequence w_l=(1+l)^(-3/2) on l≥0 satisfies w*w≤C2 w by splitting the convolution at the midpoint. Therefore summing over all ordered marked times gives
  E_p[W^k r^S_m; survives] ≤ k! C0(C1 C2)^k (1+m)^(-3/2).
Divide by the matching lower bound of the tilted normalization. The exponential series converges uniformly for any sufficiently small positive epsilon. The final surplus estimate follows by the same ballot endpoint slices with r^b replaced by (r e^epsilon)^b. No approximation to an independent real phase enters.

In particular the central part of the surviving tape contributes little on average: the same argument with one mark gives E[exp(-beta S_j)|survives]≤C (1+m)^1.5/[(1+j)^1.5(1+m-j)^1.5], so the sum over j≥J and m−j≥J is O(J^-1/2). The affine correction is asymptotically an endpoint-layer observable rather than a bulk count.

## Consequence: bulk endpoint registers retain order of the survivor census

Fix any sufficiently large constant L. All but O(exp(-epsilon L)) of the actual surviving words satisfy both Z≤L and S_m≤L. On that bank H_m is in at most floor(L)+2 possible integer values. For a given H_m and terminal residue mod 3^H_m, different words have distinct intercepts C_w: equality would force their root residues mod2^m to coincide (since 3^H_m is odd), so the deterministic parity words coincide. But C_w/3^H_m lies in [0,L], hence at most floor(L)+1 distinct intercepts share one ternary residue. This is a constant multiplicity for all but an exponentially small fraction of the bank, improving the deterministic O(m) multiplicity bound.

At actual equal terminal integer u_m, the same condition forces identical ternary residue. Summing over the bounded number of possible H_m gives at most (floor(L)+1)(floor(L)+2) good antecedents per endpoint. Thus a fixed positive fraction (in order) of the A_m physical survivors have distinct actual terminal integer values in a bounded multiplicative band above the original height X=2^m. Indeed u_m=3^S_m(u_0+Z), giving u_m≤3^L(2X+L) on the standard annulus. No statistical independence after transport is asserted; the remaining next-entrance test asks for the arithmetic intersection of these sparse images with the next survival bank.

The [rank-one inverse branch moment theorem](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f464fc2f7e7cb8a076b235136ea6032aa7afa114) similarly bounds the actual accumulated register after a first exit, but its branch law is geometry, not integer Collatz. The [Gilbreath two-row first contact](https://github.com/eliottcassidy2000/math/commit/2e03037b7e8ab1c8835d723c1eb9cb538345592d) and [Ricci-like phase inventory](https://github.com/eliottcassidy2000/math/commit/9cbaed623f778914be8b1179d81c207a4dd92a4b) suggest the next useful split: retain two endpoint layers and the actual named residue at their transport seam. This is a quantitative finite-horizon endpoint theorem, not a proof that counterexamples must satisfy a typical carry bound.
