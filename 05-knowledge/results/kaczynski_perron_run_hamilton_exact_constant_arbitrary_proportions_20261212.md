# Exact Perron-run asymptotics for arbitrary positive class proportions

2026-12-12. This sharpens [Shannon's tilted Perron scale](https://app.slack.com/archives/C0CR5PHT4LR/p1797040810569759)
and [Gauss's four-cycle Gaussian](gauss_directed_class_cycle_path_exact_asymptotic_20261212.md).
The count concerns Hamiltonian paths whose maximal runs in transitive
classes follow the specified loopless quotient; it is not a count
of all paths in a less constrained host tournament.

Let \(D\) be a fixed strongly connected quotient adjacency matrix.
Use positive tilts \(z_i\), set \(w_i=e^{z_i}-1\), and normalize so that
the Perron root of \(A=D\operatorname{diag}(w)\) is 1. Choose its right
and left Perron vectors \(h,g>0\) with \(g^{\mathsf T}h=1\).
The Perron walk \(P_{ij}=A_{ij}h_j/h_i\) has stationary law
\(\pi_i=g_i h_i\). Let the run in class \(i\) have law
\[
     \Pr(L_i=m)=\frac{z_i^m}{m!w_i},\quad m\ge1,
     \qquad \mu_i=\mathbb E L_i,\quad v_i=\operatorname{Var} L_i .
\]
Use \(M=\operatorname{diag}(\mu_i)\),
\(\bar\mu=\sum_i\pi_i\mu_i\), and \(p_i=\pi_i\mu_i/\bar\mu\).
These are the proportions selected by Shannon's tilt equations.
Let \(C\) be the asymptotic covariance per step of the visit-count
vector of \(P\). Put
\[
 \Sigma=\operatorname{diag}(\pi_i v_i)+MCM,\qquad
 Q=\Sigma^{-1}
        -\frac{\Sigma^{-1}p\,p^{\mathsf T}\Sigma^{-1}}
                {p^{\mathsf T}\Sigma^{-1}p}.
\]
The diagonal term makes \(\Sigma\) positive definite even for a
deterministic periodic walk.

For \(r\) classes with sizes \(k_i=Np_i+\sqrt N\,\delta_i\), where
\(N=\sum k_i\) and \(\delta\) varies over a bounded set, the count is
uniformly asymptotic to
\[
 \left(\prod_i k_i!\,z_i^{-k_i}\right)N^{-(r-1)/2}
 \frac{(\sum_i w_i h_i)(\sum_j g_j)\,\bar\mu^{(r-3)/2}}
 {(2\pi)^{(r-1)/2}\sqrt{\det\Sigma\;p^{\mathsf T}\Sigma^{-1}p}}\,
   \exp\!\left(-\frac{\bar\mu}{2}\delta^{\mathsf T}Q\delta\right).
\]
In particular there is no period-dependent leading multiplier after
the number of runs is summed; the periodic phase appears before
that summation and is averaged exactly once.

## 1. Exact run decomposition

For a quotient word of length \(q\), and positive run lengths using
the required class totals, the count of assignments is
\(\prod_i k_i!/\prod_{\rm runs} m!\): a transitive run orders its
assigned sites uniquely. Extract \(\prod_i k_i!z_i^{-k_i}\) and regard
the remaining length factors as probabilities under \(L_i\), with
one weight \(w_i\) per run. Telescoping the Perron transitions gives
the exact normalized count
\[
  \sum_{q=1}^N\sum_i w_i h_i\,
   \mathbb E_i\!\left[\frac1{h_{X_q}}
         \prod_{j=1}^r \Pr(S^{(j)}_{q_j}=k_j)\right],
\]
where \(q_j\) is the number of class-\(j\) visits among \(X_1,\ldots,X_q\),
and \(S^{(j)}_\ell\) sums \(\ell\) independent \(L_j\)'s.

## 2. Visits, endpoints, and the lattice mass

Here are details covering periodic quotients and possibly degenerate
visit covariance. Write \(f(i)=e_i-\pi\). Solve
\((I-P)u=f\) on the mean-zero functions (irreducibility makes 1 a
simple eigenvalue). Then the centered visit sum differs by a bounded
endpoint term from the martingale with increments
\(u(X_{a+1})-Pu(X_a)\). Its limiting covariance is the \(\pi\)-average
of the conditional covariance of this increment. The bounded-increment
CLT follows directly: for any scalar projection, multiply the
characteristic exponential by the exponential of half the predictable
quadratic variation divided by \(q\). Each conditional step then has
factor \(1+O(q^{-3/2})\), by Taylor expansion. The ergodic average of
the predictable variance tends to its stationary average, giving the
Gaussian limit in every projection. This proves the visit CLT with
covariance \(C\) from any starting state.

If the period is \(d\), omit the last \(\lfloor q^{1/4}\rfloor\)
steps when computing visit fluctuations; that changes the normalized
fluctuations by \(o(1)\). Conditional on the remaining path, the final
state mixes within its prescribed periodic class, since the
\(d\)-step transitions within that class are primitive. Thus for a fixed
starting state and fixed residue of \(q-1\bmod d\), the terminal
factor is asymptotically independent of the Gaussian fluctuation
and has mean \(d\sum_{j\ \mathrm{in\ terminal\ class}}\pi_j/h_j\).

Each \(L_j\) has span 1 and an exponential moment. The elementary
lattice local limit for its sums follows by Fourier inversion:
on a shrinking neighborhood of zero expand the centered
characteristic function to second order, and outside a fixed small
neighborhood its modulus is uniformly below one. It is uniform for
bounded normalized deviations. Applying it conditionally on
\(q_j=q\pi_j+\sqrt q\,Z_j\) and averaging over the visit Gaussian
convolves the conditional covariance \(\operatorname{diag}(\pi_i v_i)\)
with \(MCM\). Thus, for \(q-N/\bar\mu=O(\sqrt N)\), the mass inside the
expectation is asymptotic after averaging to the terminal mean times
\[
 (2\pi q)^{-r/2}(\det\Sigma)^{-1/2}
  \exp\!\left(-\frac{(k-q\bar\mu p)^{\mathsf T}\Sigma^{-1}
                    (k-q\bar\mu p)}{2q}\right).
\]
Uniformity on bounded central windows follows from the same lattice
approximation and weak convergence, using tightness of \(Z\).
In particular no assertion of a full-rank local limit for visit counts
alone is needed.

## 3. The time integral and the exact constant

For rigorously dropping tails, uniformly in \(0\le l\le N\) and
\(k_j\asymp N\) one has
\[
 \Pr(S^{(j)}_l=k_j)\le C_j N^{-1/2}
             \exp\big(-c_j(l-k_j/\mu_j)^2/N\big).
\]
When \(l\) is within a sufficiently small fixed fraction of \(k_j/\mu_j\),
tilt the length law to mean \(k_j/l\). The logarithmic moment generating
function has positive variance, so the tilt pays the stated Gaussian
penalty, and Fourier inversion gives the \(l^{-1/2}\) prefactor
uniformly over this compact family of tilts. Outside that interval,
a fixed positive or negative tilt gives exponential decay in \(N\),
stronger than the displayed bound after reducing \(c_j\).
If \(l=0\) the positive class total is impossible.
Since \(\sum q_j=q\), at least one of the deviations
\(q_j-k_j/\mu_j\) has size at least
\(|q-\sum k_j/\mu_j|/r\). The product bound therefore controls
the total-\(q\) tails at the correct \(N^{-(r-1)/2}\) scale.

Now put \(q=N/\bar\mu+s\sqrt N\). Averaging over its periodic
residue classes replaces the terminal weight by
\(\sum_j\pi_j/h_j=\sum_j g_j\). The Riemann integral in \(s\) is
\[
 \int_{\mathbb R}
 \exp[-\tfrac12\bar\mu
       (\delta-\bar\mu s p)^{\mathsf T}\Sigma^{-1}
       (\delta-\bar\mu s p)]\,ds
 =\sqrt{\frac{2\pi}{\bar\mu^3p^{\mathsf T}\Sigma^{-1}p}}\,
   \exp[-\tfrac12\bar\mu\,\delta^{\mathsf T}Q\delta].
\]
Combining with \(q^{-r/2}\sim(\bar\mu/N)^{r/2}\) and the
\(\sqrt N\) time-window factor proves the formula.

For a directed \(r\)-cycle with equal classes, \(C=0\),
\(z_i=\log 2\), \(v=2\log2(1-\log2)\) and \(\bar\mu=2\log2\).
Writing the scale in terms of the common class size \(k=N/r\),
the constant becomes \(r^{3/2}\bar\mu^{(r-3)/2}/(2\pi v)^{(r-1)/2}\).
For \(r=4\) this is \(2.1556068285\ldots\), as in Gauss's
restricted cyclic-run count.

## 4. Endpoint and periodic phase, not just the summed count

[Shannon's independent saddle proof](https://github.com/eliottcassidy2000/math/commit/afca3dde1aa62777d34c307fe7d90fdc52ddaab9)
also gives the summed constant. The probabilistic route gives the
following phase-resolved refinement. Under the uniform path measure
on counted paths, the first and last classes converge to **independent**
laws proportional to \(w_i h_i\) and \(g_j\), respectively. If the
quotient has period \(d\), and its cyclic classes are indexed in forward
order, the residue of \(q-1\bmod d\) is precisely the displacement of
these two endpoint classes. Conditional on the endpoint pair, the
normalized run count \((q-N/\bar\mu)/\sqrt N\) tends to a normal with
mean and variance
\[
 \frac{p^{\mathsf T}\Sigma^{-1}\delta}
      {\bar\mu\,p^{\mathsf T}\Sigma^{-1}p},
 \qquad \frac{1}{\bar\mu^3p^{\mathsf T}\Sigma^{-1}p},
\]
along sequences for which \(\delta\) converges. These limits do not
depend on which allowed residue is used. Before summing, the contribution
of a fixed terminal state \(j\) in its accessible phase has limiting
terminal prefactor \(d\pi_j/h_j\); the Riemann sum on that one residue
has spacing \(d\) times the unrestricted spacing. The factors cancel
and leave \(w_i h_i g_j\). The Gaussian is the completed square in
part 3 prior to integration.

## 5. Regularity wins exponentially, doubly regularity minimizes the prefactor

[Euler's odd/even comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797040889714689)
concerns the exponential term. Among **regular quotients of one odd
order** \(r=2\rho+1\), at exactly equal class sizes the exponential
terms agree. The next factor has a different extremizer: wherever a
doubly regular tournament exists, it **minimizes** the prefactor
among regular quotients, with equality only for doubly regular
quotients. More generally the prefactor increases under
majorization of the squared nontrivial imaginary spectrum.

To see this, \(P=D/\rho\) is normal (regularity makes both scores
constant), \(\pi\) is uniform, and its eigenvalues on \(1^\perp\)
are \(-a\pm i\sqrt{s}\), \(a=1/(r-1)\).
Write \(s_1,\ldots,s_{r-1}\) for the resulting squared imaginary
parts, with multiplicity. Their sum is fixed by the Frobenius norm.
On \(1^\perp\) the visit covariance for the normal walk has eigenvalues
\((1-a^2-s)/(r[(1+a)^2+s])\): this follows from the Poisson solution
by sandwiching \((I-PP^{\mathsf T})/r\) between the two resolvents of
\(I-P\). Put \(\mu=(\rho+1)\log(1+1/\rho)\) and
\(v=\mu(1+\log(1+1/\rho)-\mu)\), common to all these quotients.
The quotient-dependent factor in the asymptotic is proportional to
\[
 \prod_{\ell=1}^{r-1} G(s_\ell)^{-1/2}, \qquad
 G(s)=v+\mu^2\frac{1-a^2-s}{(1+a)^2+s}.
\]
The radial eigenvalue and endpoint multiplier are independent of the
quotient, which gives the formula after restricting \(\Sigma\).

Now \(v/\mu^2<1/r=a/(1+a)\): putting \(x=1/(2\rho+1)\),
the needed rearrangement is
\(\log((1+x)/(1-x))>2x/(1+x^2)\), which follows already from the
linear term of its odd power series. With \(B=(1+a)^2\),
\(J=\mu^2-v>0\), \(E=2(1+a)\mu^2\), one has
\(G(s)=(E-J(B+s))/(B+s)\) and \(E/J<2B\). Therefore on the
admissible spectrum the second derivative of \(\log G(s)\) is
\[
     (B+s)^{-2}-(E/J-B-s)^{-2}<0 .
\]
The arguments of the denominators are positive since \(G(s)>0\).
Strict concavity gives the claimed comparison and equality only
when all \(s_\ell\) are identical. Their common value must be
\(r/(r-1)^2\); equivalently the base skew Gram is \(rI-J_r\)
where \(J_r\) is the all-ones matrix, the doubly regular case.

For example at \(r=7\), the forward differences \(\{1,2,3\}\)
and the Paley differences \(\{1,2,4\}\) give two regular circulants.
Using their elementary sine spectra, the first has prefactor
\(1.050559633956\ldots\) times the Paley one at the same equal class sizes.
The comparison does not change the common exponential term.
