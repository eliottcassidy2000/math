# A Markov physical-copy seam needs exactly rank(P)-1 linear coordinates

The iid vertex martingale seam has a finite-state sequel for genuinely correlated inputs. Consider a chain of r>=2 physical layer types ordered by induced embeddability, the increasing compatible search, and a strictly positive alphabet transition matrix P. Write s(a) for layer size, mu for its stationary mean, z for the last target landing type, a for the next request, and h_a(z) for the positive hitting-time mean of the upper tail U(a). The target can be the same word: after a fixed first omission its next request is known at the current target stopping time.

## First gauge: remove the vertex-weight drift within each step

Solve (I-P) beta = Ps-mu*1, with arbitrary additive normalization. The right side has stationary mean zero, so beta is defined. For a search step of length G, let M be the actual mass of its newly exposed vertices and z' its ending type. Optional stopping of the bounded-increment corrected mass process gives
\[
\mathbb E[M+\beta(z')-\beta(z)\mid a,z]=\mu h_a(z).
\]
The geometric tail from strict positivity makes optional stopping harmless. Thus a common endpoint gauge reduces the remaining physical drift to nothing but a matrix of mean entrance times. At every step, subtract the displayed mean to get an exact martingale increment; no need to approximate the mass, position, or conditional law.

## The exact size of the remaining readout

Write h_a as a column indexed by z, with h_1=1 since the bottom request accepts everything. First-step decomposition gives
\[
h_j=1+P g_j,\qquad (g_j)_b=\mathbf 1_{b<j}\,h_j(b),\quad j=2,\ldots,r.
\]
The columns 1,g_2,...,g_r are a basis: the last r-1 have staircase support on the first r-1 symbols and strictly positive diagonal in that triangle. Since P1=1, the full entrance-mean matrix H=[h_a] consequently has rank exactly rank(P). After constants are accounted for, the minimal exact linear readout of all remaining drifts uses rank(P)-1 scalar functions of the last landing state. Explicitly choose a basis of the columns of H modulo constants, and use the associated coefficients with the current request. A nonlinear deterministic state label may merge two landing states iff their rows of P are identical: the same basis identity gives equality of every entrance mean iff the two P-rows agree.

This gives an exact compensated Markov copy for any physical chain. It adapts to the actual transition matrix, rather than tracking all landing symbols whenever the rank is small.

## Why a single endpoint gauge cannot do more

Suppose one instead wants the raw physical displacement, corrected only by one target endpoint potential gamma, to be an exact martingale for every state and request, with target mean Gamma*s(a). The bottom request makes a single Markov step, so necessarily Gamma*s(1)=mu and gamma=beta modulo constants. Now every h_j must be constant in z; the rank identity says rank(P)=1, i.e. every row of P is the same. Conversely an iid row law has no landing-state coordinates, and the familiar upper-tail choice Pr(U(j))=s(1)/s(j) gives exactly the desired seam.

Even allowing a different bounded endpoint potential for each preceding request cannot help the exact local identity. After a bottom request, compare the next bottom step from any old request at each admissible z with the bottom-after-bottom equation. The old potentials are forced to agree with the bottom potential on their respective landing sets. Thus the same rank obstruction and the same compensator apply. This is a claim about exact local drift, not absence of Gaussian cancellations after averaging.
