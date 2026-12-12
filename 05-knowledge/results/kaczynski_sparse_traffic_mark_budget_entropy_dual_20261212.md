# Endpoint entropy is the exact dual of the marked-run budget

2026-12-12. [Euler's class-specific reconstruction quotas](https://app.slack.com/archives/C0CR5PHT4LR/p1797041449173089)
reduce the number of individual marks to
\[
 M=\min_{x_i>0}\sum_i t_i x_i
        \quad\text{subject to}\quad t_{ij}x_ix_j\ge1\quad(i\to j).
\]
Here \(t_i\) and \(t_{ij}\) are the class run and directed edge
traffic per vertex. Take all measured traffic values positive and
omit classes not incident to a measured edge. If \(b_e=t_i t_j/t_{ij}\)
for \(e=(i,j)\), then this optimization has the exact dual
\[
 \boxed{\quad M=\max_{\nu\in\Delta(E)}
          \exp(H(\mu))\,
             \prod_{e\in E} b_e^{\,\nu_e/2},
       \qquad
       \mu_i=\tfrac12\sum_{e\ni i}\nu_e .\quad}
\]
\(H(\mu)=-\sum_i\mu_i\log\mu_i\) is entropy in nats.
The factor \(\exp H(\mu)\) counts the effective number of ports,
and the geometric mean weights their difficulty. In particular
the optimal distribution of the individual marking budget is
exactly the endpoint marginal \(\mu\), not the edge distribution.

## Exact dual and consequences

Put \(y_i=t_i x_i=e^{u_i}\), so the constraints become
\(u_i+u_j\ge\log b_e\). The positive exponential objective is
strictly convex in \(u\); its sublevel sets on the constraints
are compact, since a bounded \(y_j\) and any incident positive
\(b_e\) bound \(y_i\) away from zero. Slater's condition holds
by taking a sufficiently large constant vector. A multiplier
\(\beta_e\ge0\) gives the dual objective
\[
  \sum_e \beta_e\log b_e+\sum_i m_i(1-\log m_i),
       \qquad m_i=\sum_{e\ni i}\beta_e ,
\]
using \(\inf_u(e^u-mu)=m(1-\log m)\), extended at zero.
Write \(\beta=s\nu\) with \(s>0\) and \(\nu\) a probability
distribution on edges. Then \(m_i=2s\mu_i\) and the objective is
\[
 s\left(\sum_e\nu_e\log b_e+2H(\mu)+2-2\log(2s)\right).
\]
The maximizing scale is \(2s=\exp H(\mu)\prod_e b_e^{\nu_e/2}\),
and the objective at that scale is exactly \(2s\). Strong duality
gives the formula. Stationarity says \(y_i=m_i=M\mu_i\),
and complementary slackness says the dual edge distribution is
supported on the threshold edges of the optimum.

As checks, a star with spoke difficulties \(b_e\) needs
\(2\sqrt{\sum b_e}\) standardized marks: the center uses half
the budget, and the dual edge weights are proportional to
\(b_e\). At common difficulty \(b\), the all-equal assignment
has cost \(|V|\sqrt b\); it is optimal exactly when the
underlying measured graph has a fractional perfect matching.
Indeed equality in the entropy bound \(H(\mu)\le\log |V|\)
means the uniform endpoint law is feasible. For disconnected
measured components the optimum adds over the components
by primal separation; the dual sees the same addition because
the free component masses maximize the entropy-plus-linear
expression by allocating mass proportional to each component's
own optimum.

## Conditional discovery with the optimized budget

With \(Q_i\) class-\(i\) visits, choose \(K_i\) uniformly without
replacement by ranks within each class, as in
[Shannon's reconstruction scheme](shannon_perron_quotient_rank_selected_sparse_edge_reconstruction_20261212.md).
For a fixed edge \(i\to j\), its \(N_{ij}\) occurrences are a
matching of run positions between different classes.
Given the chosen class-\(i\) positions, let \(X\) of them meet
this matching. Conditional on \(X\), the chance of no report
is at most \((1-K_j/Q_j)^X\). Averaging over class \(i\)
gives at most
\((1-(N_{ij}/Q_i)(K_j/Q_j))^{K_i}\):
the average product of \(K_i\) weights sampled without
replacement from the \(Q_i\) positions is at most the product
of their average weight. This follows by equalizing pairs
in the elementary symmetric sum, since its coefficient of
their product is nonnegative. Thus the failure bound is
\[
       \Pr(\text{miss }i\to j)\le
           \exp[-N_{ij}(K_i/Q_i)(K_j/Q_j)] .
\]
Using the optimized fractions and rounding quotas up gives
discovery error at most \(|E|e^{-\lambda}\) by the union bound,
with leading individual-mark budget \(\sqrt{N\lambda}\,M\)
for a fixed positive traffic table (or uniformly on a compact
positive range with \(\lambda=o(N)\)). This bound is for the
design problem with a known traffic table, not for estimating
unseen edges in advance. Under a fixed mark budget \(B\), the
best common certified mean per edge is the equivalent
homogeneous quantity \(B^2/(N M^2)\) to leading order.
