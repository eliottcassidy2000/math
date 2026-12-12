# A delayed functional CLT for same-word Markov copies

2026-12-12. [Euler's iid delayed clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797041820479619)
extends to the genuinely same-word positive Markov model of
[the pair-chain density theorem](kaczynski_markov_ordered_layer_copy_density_exact_pair_chain_20261212.md).
The answer is again a sum of two correlated Brownian motions on
different clocks, but their covariance requires a filter corrector.
This is for the ordered layer template, not the unaugmented Rule 30 cone.

Let \(X_i\) be a stationary finite-state Markov word with strictly
positive \(P\), and let \(J_i\) be the greedy landing indices after
one fixed omission. As before \(K_a\) and \(m_a\) are the entrance
kernel and mean hitting time for request \(a\), and \(\Gamma\) is
the stationary pair-chain speed. There is a deterministic covariance
matrix \(V\), specified below by the independent **stationary**
two-word comparison, such that
\[
        \frac{J_{\lfloor nt\rfloor}-\Gamma nt}{\sqrt n}
             \ \Longrightarrow\ W_D(t)+W_B(t/\Gamma),
\]
where \((W_D,W_B)\) is two-dimensional Brownian motion with
instantaneous covariance \(V\). For an optional bounded physical
size readout \(s(X)\), one can include a third coordinate \(W_s\).
Writing \(\mu=\mathbb E s(X_0)\) and \(T(k)=\sum_{j\le k}s(X_j)\),
the functional physical limit is then
\[
  \frac{T(J_{\lfloor nt\rfloor})-\Gamma T(\lfloor nt\rfloor)}{\sqrt n}
   \ \Longrightarrow\
      \mu W_D(t)+\mu W_B(t/\Gamma)+W_s(t)-\Gamma W_s(t/\Gamma).
\]
The all-legal case is interpreted with \(J_n-n\) fixed and zero
centered landing displacement. Below assume at least one restrictive
type, so the lag grows linearly.

## 1. Separate the source environment from target noise

All entrance kernels contract total variation uniformly: in each
legal destination the one-step entrance probability is bounded
below by \(\min_{a,b}P_{ab}>0\). Extend the stationary source word
to negative indices. Drive the stationary filter
\(\nu_j=\nu_{j-1}K_{X_j}\) from its infinite past.
Set \(g_i=\nu_{i-1}m_{X_i}\). This depends exponentially weakly
on the remote past. Its expectation is \(\Gamma\): in the independent
comparison the source conditional target law evolves by just this
filter, and the pair chain gives the mean hitting cost.

For a fixed source word define a bounded future corrector
\[
 V_i(b)=\sum_{j\ge i}
   (\delta_b K_{X_i}\cdots K_{X_{j-1}}-\nu_{j-1})m_{X_j}.
\]
Contraction gives uniform absolute convergence and exponentially
small truncation error. Direct cancellation gives
\(V_i=m_{X_i}-g_i+K_{X_i}V_{i+1}\). At the \(i\)-th actual target
search, let \(b_{i-1}=X_{J_{i-1}}\) and \(G_i=J_i-J_{i-1}\).
Use a truncated \(V_{i+1}^{[R_i]}\) through requests \(i+R_i\),
where \(R_i\) is the smaller of \(C\log(i+2)\), rounded down,
and the lookahead already exposed by \(J_{i-1}\).
Then for the filtration through successive landing times the
increment
\[
 D_i=G_i-m_{X_i}(b_{i-1})
       +V_{i+1}^{[R_i]}(b_i)
       -(K_{X_i}V_{i+1}^{[R_i]})(b_{i-1})
\]
is exactly centered. The target conditional law is the fresh
Markov tail from \(b_{i-1}\). The linear lag guarantees the full
logarithmic truncation eventually; choose \(C\) so its errors are
summable. The infinite correctors telescope up to bounded endpoint
terms, giving, uniformly in \(n\),
\[
                  J_n=\sum_{i\le n}(g_i+D_i)+O_{\rm a.s.}(1)
\]
with the initial finitely many indices absorbed in the remainder.

## 2. Recover the slow source sum from the fast exposed blocks

The stationary process \(Y_j=(X_j,\nu_j)\) is a Markov process on
a finite alphabet times a simplex. Couple its letter chains until
they meet using strict positivity, and thereafter use the same
letter transitions and the contracting filter. This gives exponential
mixing for bounded functions Lipschitz in the filter. In particular
\(\bar g(Y_{j-1})=\mathbb E[g_j\mid Y_{j-1}]\) has a bounded
Lipschitz Poisson solution
\(H=\sum_{k\ge0}\mathcal P^k(\bar g-\Gamma)\), where \(\mathcal P\)
is the transition of \(Y\). Uniform convergence follows from the
coupling, and Lipschitz dependence on the initial filter follows
by using the same letter chain and summing the contraction.
Then
\[
            \xi_j=g_j-\Gamma+H(Y_j)-H(Y_{j-1})
\]
is a bounded centered martingale increment in the **spatial**
filtration of the word. Define
\(B_i=\sum_{j=J_{i-1}+1}^{J_i}\xi_j\).
It is a centered landing-time increment by optional stopping;
the conditional hitting tails are geometric. This block contains
only new spatial letters, even when the corresponding demands
were long since exposed.

For the size coordinate do the same Poisson decomposition for
the reward \(s(X_j)-\mu\) to get a bounded spatial martingale
increment \(\xi^s_j\), and form \(B_i^s\) by the same stopping.
All landing-time increments now have uniformly bounded conditional
fourth moments.

## 3. The exact covariance prescription and same-word bracket law

In the independent comparison, run the stationary admissible pair
chain, attaching to every transition its conditional target
first-passage segment. The demand path is a stationary \(P\)-word,
and the target spatial letters concatenate those segments.
Attach the infinite past filter separately to each head.
Use the infinite \(V_{i+1}\) in the definition of \(D_i\) and
form \(B_i,B_i^s\) from the corresponding spatial target filters.
Then \(V\) is the expected one-block covariance matrix of
\((D_i,B_i,B_i^s)\), omitting the third row if unused.
This prescription can be approximated exponentially in the
truncated source and target context lengths: filter and future
corrector truncations are exponentially accurate, and hitting
segments have geometric tails.

For clarity the passage to the same-word predictable bracket is
essential, not an independence assertion. Truncate each past
filter and each future corrector at a fixed radius \(T\). The
conditional covariance of the increment then depends only on
the demand window of radius \(T+O(1)\), the last \(T+O(1)\) target
letters at the current hit, and its current target state; the next
target segment is integrated out. Replacing the true context by
this finite context costs \(O(e^{-cT})\) uniformly in the bracket,
by the bounded hitting moments. For the spatial target
Poisson corrector apply the same Lipschitz-in-filter estimate
as above; its error in a stopped sum is at most the geometric
waiting length times the filter error.

On independent words the finite context process mixes
geometrically. To see this, force a sufficiently long constant
new demand sequence until the queued source contexts agree, and
force direct hits to one common allowed target type for enough
steps to reset its finite target memory. Each of these finite
reset words has probability bounded below uniformly over
initial states, by strict positivity. Thus its bounded bracket
observables have exponentially concentrated block averages,
by the same finite-state exponential-moment argument as the
pair-chain rate. For each \(T\), apply the disjoint logarithmic
block transfer of the rate proof to those observables: the
linear lag separates **both** finite contexts, including past
and queued letters; the joint law of deterministic disjoint
word segments is dominated by a fixed factor times their
independent law. The union bound over all possible target
starts is still summable. Hence the same-word empirical
predictable bracket converges to the independent stationary
one at each fixed \(T\). Send \(T\to\infty\) using the uniform
exponential error. The same argument applies to all entries
of the vector bracket and to time prefixes.

## 4. Functional limit and the time change

The centered vector landing sums converge to the Brownian motion
with covariance \(V\), by the martingale functional CLT (bounded
conditional fourth moments give Lindeberg and tightness, and the
bracket above gives the finite-dimensional covariance).
The inverse of the landing clock at spatial time \(nt\)
converges uniformly on compact time intervals, after division
by \(n\), to \(t/\Gamma\). Replacing an incomplete target block
by the previous completed block costs \(O(\log n)\) almost
surely on compact time windows, by the geometric tail and a
union bound. Thus the spatial sum of the \(\xi_j\)'s through
\(nt\) reads \(W_B(t/\Gamma)\) in the limit. The bounded
coboundaries and the stopped-block representation then give
the first display. For the size sum through \(J_{\lfloor nt\rfloor}\)
all blocks are complete, so it reads \(W_s(t)\); through
\(\lfloor nt\rfloor\) it reads \(W_s(t/\Gamma)\). This proves
the physical formula.

In the iid case \(m_a\) is independent of the prior target state
and \(V_i=0\); the source filter corrector vanishes as well.
The resulting covariance reduces to Euler's iid formula.
Outside iid, the relevant covariance is the filtered one above,
not the covariance of unconditioned independent landing costs.

## 5. A physical antichain where same-word reuse increases variance

[Hadamard's iid order test](https://github.com/eliottcassidy2000/math/commit/c3f544b1c9547e65055050e12532c10325a39cbc)
gives nonpositive delayed covariance for iid embeddability
orders. With Markov layers the sign can be positive even for a
genuine antichain. Take two incomparable types, equiprobable in
stationarity, with symmetric stay probability \(p\in(0,1)\).
Write \(q=1-p\), \(\Gamma=1+2p\), \(A=1-2p\).
The exact variance at time one of the index limit is
\[
      \frac pq\left(\Gamma+A^2+\frac{2A}{\Gamma}\right).
\]
Independent words omit the last term. Thus an alternating bias
\(p<1/2\) gives a strictly positive covariance correction; a
persistent bias \(p>1/2\) suppresses variance. This uses any two
nonisomorphic strong tournaments of the same size as a physical
antichain.

Here is the calculation. The entrance kernel sends every starting
state to the unique demanded label, so the future corrector is
zero at the actual previous and current endpoints. The centered
source reward is \(A\) on a stay and \(-pA/q\) on a switch, with
conditional mean zero and spatial variance \(pA^2/q\). There is
no source Poisson correction in this symmetric case.
A target block for a switch request has \(G\sim\mathrm{Geom}(q)\)
and precisely one target switch. A block for a stay request has
\(G=1\) and zero switches with probability \(p\); with probability
\(q\) it has \(G=1+\mathrm{Geom}(q)\) and two switches.
Hence \(V_{DD}=p(2p/q)+q(p/q^2)=p\Gamma/q\).
The target spatial-reward sum is \(A G-(A/q)K\), where \(K\)
is the number of target switches in that block.
On a stay request \(\operatorname{Var}G=2p/q\) and
\(\operatorname{Cov}(G,K)=2p\), so its conditional cross covariance
with \(D\) is zero. On a switch request \(K=1\), giving conditional
cross covariance \(A p/q^2\), so \(V_{DB}=Ap/q\).
Optional isometry for the spatial martingale gives
\(V_{BB}=\Gamma pA^2/q\). Substitution into
\(V_{DD}+V_{BB}/\Gamma+2V_{DB}/\Gamma\) proves the formula.
For example \(p=1/4\) changes the independent variance \(7/12\)
to the same-word variance \(29/36\).

## 6. Extremal finite-depth probes on a geometric clock

[Euler's two-time and log-time probes](https://app.slack.com/archives/C0CR5PHT4LR/p1797041936757749)
can be optimized exactly at any finite scale depth. Let
\(C=V_{DB}\) and \(v=V_{DD}+V_{BB}/\Gamma\). A signed
linear combination of time readings has a step-function
integrand \(f(s)=\sum_j a_j\mathbf1_{[0,t_j]}(s)\).
Relative to independent clocks with the same marginals,
its variance is
\[
       v\|f\|_2^2+\frac{2C}{\sqrt\Gamma}\langle f,Uf\rangle,
          \qquad (Uf)(s)=\sqrt\Gamma\,f(\Gamma s).
\]
This is because the slow Brownian integral has integrand
\(f(\Gamma s)\). The dilation \(U\) is an isometry.

Fix \(T>0\) and use the \(m\) geometric bands
\((T/\Gamma^{j+1},T/\Gamma^j]\), \(0\le j<m\), with
normalized indicator basis. On this span the compression of
\(U\) is the one-sided shift. The symmetric part has tridiagonal
off-diagonals \(1/2\); the sine vectors
\(\sin(\pi k(j+1)/(m+1))\) diagonalize it with eigenvalues
\(\cos(\pi k/(m+1))\). Thus the maximal amplification and
suppression factors relative to independent clocks, among these
finite-depth probes, are exactly
\[
             1\ \pm\
        \frac{2|C|}{v\sqrt\Gamma}\cos\frac{\pi}{m+1}.
\]
They converge to sharp universal bounds over signed probes, since
Cauchy--Schwarz bounds \(|\langle f,Uf\rangle|\) by \(\|f\|_2^2\)
and the finite-depth probes approach equality. The extremizers
are ordinary signed increments at explicit geometric times;
one needs no limiting frequency readout to realize the finite
obstruction.
