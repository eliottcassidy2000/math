# Polylogarithmic two-ended checkpoints recover almost the full ballot power

Status: theorem for all visits of any hypothetical infinite injective positive shortcut Collatz orbit, with an explicit stronger exponent on the no-111 sublanguage. It does not prove ordinary Collatz.

Let alpha=log_3 2. Let H=H_2(alpha) for unrestricted parity; if the orbit's tail avoids 111, let H=H0=.3591939955846… instead. Define the tilted odds parameter w as alpha/(1−alpha) for unrestricted parity, and w=z(1+z+z²) for no-111, where (z+2z²)/(1+z+z²)=alpha/(1−alpha). Put kappa=log_3 w. Uniformly in the initial seed and for X large enough,
    V(X) = O( X^H (log X)^(−3/2) (log log X)^(2+4 kappa/H) ).
In particular for every epsilon>0,
    V(X)=O_epsilon(X^H/(log X)^(3/2−epsilon)).
For a tail restriction V counts that tail. The value of H is not lowered. This improves the earlier [single-checkpoint critical-entropy proof](https://github.com/eliottcassidy2000/math/commit/d6d519a7a6507ba966004ebc306d4a5f8be7e265) and [lacunary suffix contraction](https://github.com/eliottcassidy2000/each-problem/commit/62834d57e3395d519928b1176b9cb35845c63fd7). In contrast to a dense bank with k shifts, the endpoint weighting now only pays a polylogarithmic factor in k, even for the much steeper no-111 tilt.

## 1. The counting laws, not orbit randomness

Set k=ceil(log_2 X) and S_t=A_t−alpha t for the odd count A_t in a k-word. Under independent Bernoulli(alpha) counting measure a word has inverse weight 2^(kH) w^(−S_k).

For no-111 use the three-state automaton of trailing-one counts 0,1,2. Its weighted transfer M has edges r→0 of weight 1 and r→r+1 of weight w for r=0,1. Put Z=1+z+z². The right Perron vector v=(1,(1+z)/Z,1/Z) has eigenvalue Z when w=zZ. Its Markov transition is M_ij v_j/(Z v_i). From a zero, the successive runs before the next zero have lengths a∈{0,1,2} with probabilities z^a/Z. Their mean is alpha/(1−alpha), so the stationary odd frequency is alpha. The probability of a word starting in state 0 is w^A_k v_end/(Z^k v_0). Consequently its inverse weight is bounded by a constant times Z^k w^(−A_k)=2^(kH0) w^(−S_k). One may use the stationary Markov path measure instead, charging a constant inverse stationary state-0 probability; this dominates the original state-0 counting measure. The measure is only a counting device, never a model for actual orbit parities.

Two properties for the unrestricted and the no-111 forward/reversed counting chains:

(a) Uniform middle local concentration: any integer count on a length-m segment, conditional on an initial state, has probability O(1/sqrt m). For Bernoulli this is Stirling. For no-111, after the first zero (within at most three steps) the interzero intervals are iid L∈{1,2,3} with strictly positive probabilities. If there are b zero renewals by time m, the sum of b such intervals is in an interval of at most three integer sites, and b≥m/3−O(1). The iid maximum atom is O(b^(−1/2)) by Fourier inversion: the probabilities of L=1 and 2 are positive, giving characteristic modulus squared ≤1−c sin²(u/2). Condition on the first zero, then sum over those at most three terminal-time sites. The reversed stationary chain has the same sum distribution as the forward stationary chain; conditioning on any initial reversed state costs at most the inverse of a positive stationary mass. This proves uniformity.

(b) Bounded martingale correction and nondegenerate block variance. In the finite Markov chain, let f(state) be the conditional mean centered increment. Solve (I−P)h=f on the mean-zero subspace (irreducible primitive P); h is bounded. Then S_t+h(X_t)−h(X_0) is a bounded-increment martingale. The same construction works in reversed time, and with sign change. In the no-111 chain, four-step martingale increments have conditional variance bounded below uniformly: from every initial state the words 0000 and 0010 are possible, have the same final state 0, and differ by one in count. In the reversed chain, reverse pairs of four-step words from 0 to each terminal state (0: 0000/0010; 1: 0001/0101; 2: 0011/1011); again the correction cancels and counts differ by one with probabilities bounded below. Thus on the four-step skeleton the martingale has uniformly bounded increments and conditional variances bounded above and away from zero. Bernoulli already has these properties at every step.

## 2. Interpolating a sparse set of tests

For some small fixed c_m>0, choose a grid of integer times covering the first floor(k/3) steps: every time up to J=ceil(C_m (log k)^4), then steps of size max(1,floor(c_m t/(log k)^3)), clipped to the endpoint. For large k, the grid has O((log k)^4) points: beyond J the increments have relative size comparable to (log k)^−3, so O((log k)^4) increments suffice. Use the mirrored grid of actual prefix times k−t in the last third, and the endpoint k. Let d be the number of distinct tested times, d=O((log k)^4). 

By the bounded martingale correction and the maximal Azuma–Hoeffding bound for bounded martingale increments (from the exponential supermartingale and stopping at first crossing), the probability of an interpolating segment from t to t+m exceeding sqrt(t)/log k in absolute centered-count fluctuation is at most 2 exp[−c' (t/(log k)^2)/m] for t≥J, since the bounded correction is negligible. With m≤c_m t/(log k)^3, choose c_m sufficiently small to make this ≤k^(−M−6) for any chosen fixed M. Union bound over both grids gives failure O(k^(-M)), uniformly in the initial tilt state. Apply in forward and reversed stationary time. Hence outside this exceptional event, a sampled one-sided barrier ±L extends to the continuous discrete-time barrier ±(L+sqrt(t)/log k) on each relevant outer third (using sqrt(previous t)≤sqrt(current t)); early times were all sampled.

## 3. Uniform survival below a slowly growing square-root barrier

Here is a martingale survival lemma also valid for the centered Markov walks in section 1. For fixed horizon k, epsilon_k=1/log k and L≥0, probability of staying above −L−epsilon_k sqrt(t) through m≤k is O((L+1)/sqrt(m+1)), with constants independent of L,k. Use the bounded correction, pass to the four-step skeleton and enlarge L by an absolute constant (the factor 2 in sqrt(4t) changes epsilon by a constant). Thus it suffices to show the assertion for a bounded-increment martingale M_t with conditional variance at least v>0. The upper-barrier case follows by negation.

Let tau be its first lower crossing of −g(t), g(t)=L+epsilon sqrt(t), and stop at Z=min(tau, first upper hit sqrt(n), n). For bounded n this is a legitimate stopped martingale. The expected negative part at Z is bounded by C+E g(Z), because bounded increments give bounded undershoot at lower exit; if no lower exit, M_Z≥−g(Z). Since E M_Z=0 the expected positive part is the same. Therefore
    Pr(upper hit first by n)≤(C+E g(Z))/sqrt n.
Moreover when L≤sqrt n (else the desired estimate is trivial), both positive and negative overshoots are O(sqrt n), so E M_Z²≤C sqrt n (1+E g(Z)). The conditional quadratic-variation martingale and variance lower bound give E Z≤C sqrt n(1+E g(Z)), hence Pr(Z=n)≤C(1+E g(Z))/sqrt n. The event tau>n lies in the union of an upper hit or Z=n. Also
    E g(Z) ≤ L+Σ_{t=1}^n [g(t)−g(t−1)] Pr(tau≥t)
           ≤ L+C epsilon Σ_{t=1}^n Pr(tau>t−1)/sqrt t.
With u_n=Pr(tau>n) and b_n=sqrt(n+1)u_n this gives
    b_n ≤ C(L+1)+C epsilon Σ_{t=1}^n b_(t−1)/t.
Discrete Gronwall yields b_n≤C(L+1) exp(C epsilon log(n+1)). Since epsilon=O(1/log k), this factor stays uniformly bounded for n≤k, proving the lemma. No limiting Brownian barrier approximation is needed.

## 4. Same-orbit success budget and the unsuccessful count

From the [uniform reciprocal summability theorem](https://github.com/eliottcassidy2000/math/commit/d6d519a7a6507ba966004ebc306d4a5f8be7e265), every forward segment of the hypothetical injective orbit has a total multiplicative carry factor ≤C_0, absolute. Thus for visited start x≤X,
    T^t x ≤ C_0 X 3^{S_t}.
Let C_1=B d^{1/H} with large fixed B, and set L=log_3(C_0 C_1). A test with S_t≤−L certifies image ≤X/C_1. Since each fixed shift is injective on the same orbit, successful starts are at most d V(X/C_1). Every remaining start belongs to a different k-word (parity determines residue modulo 2^k≥X), and fails all tests.

Under the tilt, unsuccessful words have endpoint s=S_k>−L. The part with s>D log k has weighted count O(2^{kH} k^{-10}) for fixed sufficiently large D (by the endpoint weight itself). On the remaining part, the forward sampled first third has S_t>−L and the backward centered sampled last third obeys R_t=S_k−S_(k−t)<D log k+L. Outside the k^(−M) interpolation failure event they obey the two respective continuous barriers L+sqrt(t)/log k and D log k+L+sqrt(t)/log k. The exceptional weighted count is O(2^{kH} w^L k^(−M)), negligible with M large, because L=O(log log k).

By the survival lemma the two outer events cost O((L+1)/sqrt k) and O((D log k+L+1)/sqrt k). For each possible endpoint unit interval, the untested central third contributes O(1/sqrt k) by local concentration. For the iid law this is immediate by independence. For the stationary Markov law, condition on the two literal outer segments; the middle bridge has fixed end states and prescribed count. Its unnormalized probability is bounded by the unconditional maximum count probability from its starting state. Probability of the last segment conditional on its initial state is at most its stationary mass times the inverse of the minimum state mass. Summing both outer segments therefore bounds the joint event by a constant times the product of the two survival probabilities and the middle local bound. No conditional independence of actual orbit increments is asserted.

Using even the relaxed bound (log k)^2/k for the two survival probabilities, the weighted endpoint sum over s>−L is O(w^L), because s is unit-spaced and w>1. Thus the unsuccessful count is
    O(2^{kH} k^(−3/2) (log k)^2 w^L)
    = O(X^H k^(−3/2) (log k)^(2+4 kappa/H)),
since w^L=O(d^{kappa/H}) and d=O((log k)^4).

## 5. Close the recursion

With G(X)=X^H (log X)^(−3/2)(log log X)^(2+4 kappa/H), we have
    V(X)≤d V(X/C_1)+O(G(X)).
The slow factors change by 1+o(1) on X/C_1 uniformly, since log C_1=O(log log log X). Also d C_1^(−H)=B^(−H). Choose B sufficiently large and induct in height (bounded X covered by V(X)≤X). This proves the displayed uniform theorem for both parity languages. 

The method separates physical injectivity from counting-law concentration: use few named fixed shifts to recycle successful states, then interpolate their missing comparisons probabilistically only on the full symbolic word bank. The almost full ballot exponent does not exclude very sparse divergent orbits, nor settle Gilbreath. A decisive next test is an actual entropy-exponent reduction in the high-odd words by a simultaneous 3-adic return receipt, not a stronger logarithmic correction.
