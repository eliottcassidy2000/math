# Pinning the shared prime average: a marked zero and the power-of-two comparison graph

This follows the [Collatz transport and its blind coordinate](../grh_collatz_dyadic_transport_20261208/README.md) and the [deterministic GRH frequency schedule](../grh_deterministic_frequency_marked_boards_20261208/README.md). A zero-mean contrast **among eligible parity words** deletes the original L-function term. Here we take contrasts against an **ineligible residue cell**, which is known to be zero for first primes above a cutoff. This keeps the original average exactly. It gives a sharp geometric bound but does not prove the square-root arithmetic estimate.

## 1. The prime-forbidden cell supplies an absolute anchor

Let a_n be any complex weights carried by primes above R. They can include a Dirichlet character or any particular frequency-marked GRH window. In one parity branch w, write A_w(b) for the sum of its a_n on n=b mod p, with p<=R prime. Then A_w(0)=0. Collatz transports this pin rather than removing it. The word map modulo p>=5 is x -> u_w x+v_w with u_w=3^(#odd steps)/2^m a unit. In endpoint coordinates the pinned cell is v_w. Retaining that mark is sufficient: undo the shift and unit scaling on the pair labels. One must not merge different endpoint pin locations into one unmarked clock before taking the comparison.

For example, with e(s)=exp(2pi i s), summing nonzero additive probes on the original clock gives

    sum_(a=1,...,p−1) sum_b A_w(b)e(ab/p) = −sum_b A_w(b).

Every individual probe has zero mean on the whole clock, but their sum is −1 on the eligible cells. This is why the contrast sees the shared average instead of deleting it. In endpoint coordinates the same probe is e(a u_w^(-1)(b−v_w)/p). Sum these aligned reads across the parity words for the original score. This identity does not require independence or equidistribution of those words among primes.

## 2. A sharp dyadic Poincaré bound with the pin retained

For a score vector A on Z/p with A(0)=0, let L=ceil(log_2 p) and measure only dyadic edges:

    E(A)=sum_(j=0,...,L−1) sum_b |A(b+2^j)−A(b)|²,
    lambda_k=sum_(j=0,...,L−1) |1−e(2^j k/p)|².

This is a sparse selection of pair comparisons of the original weighted tournament; the norm simply forgets their sign after the pin is marked. For k≠0 the eigenvalues lambda_k are positive. The exact best inequality is

    |sum_b A(b)|² <= [p sum_(k!=0) 1/lambda_k] E(A).

Indeed put Ahat(k)=p^(-1)sum_b A(b)e(−kb/p). The pin gives Ahat(0)=−sum_(k!=0) Ahat(k), and the energy is p sum lambda_k |Ahat(k)|². Weighted Cauchy gives the formula, with equality by taking Ahat(k) proportional to 1/lambda_k and choosing its mean by the pin. This works for complex scores and for any connected collection of cyclic shifts.

With only the unit step the sharp constant is p(p²−1)/12. One can obtain it by solving -discrete-Laplacian g=1 on the interval of p−1 unpinned sites, with boundaries g(0)=g(p)=0: g(i)=i(p−i)/2, whose sum is that constant. For the L dyadic steps, the sharp constant is instead

    (1+o(1)) p²/(2L).

Here is a proof of the nontrivial upper estimate. For nonzero k, repeatedly doubling k/p mod 1 reaches circular distance at least 1/4 from zero within the L reads, so lambda_k>=2. A visit to [1/4,3/4) is detected by a transition of adjacent binary digits of k/p. Hence lambda_k<L/2 implies fewer than L/4 such transitions among the first L+1 digits. Since any such binary prefix determines an interval shorter than 1/p, the number of low-eigenvalue modes is at most 2 sum_(j<=L/4) binom(L,j)=O(p^eta) with some eta<1 (binary entropy H(1/4)<1). Their reciprocal contribution is o(p/L).

On all residues (including k=0), lambda_k has mean 2L and variance O(L) by orthogonality of the cosines: the 2^j are distinct mod p and a frequency can coincide with at most one other frequency up to sign. On lambda_k>=L/2 the reciprocal differs from 1/(2L) by at most a constant times |lambda_k−2L|/L². Cauchy gives total error O(p/L^(3/2)), proving the asymptotic. Conversely any L nonzero cyclic shifts have the same mean eigenvalue 2L on the full spectrum; Jensen on the nonzero modes gives best constant at least (p−1)^2/(2L). Thus the powers of two are **asymptotically optimal even in the leading constant** among L-shift clocks. The improvement is geometric conditioning, not a bound on the actual prime-weight energy.

For several parity branches, there is no need to pay for each branch separately: carry their pins back to 0, add the score vectors, and only then square the aligned edge differences. That is the same operation order as keeping the signed mixed terms in a tournament.

## 3. Several sieve pins: optimal additive budget and the remaining limit

Let D be a family of squarefree denominators 1<d<=R, optionally coprime to 6 so all Collatz word slopes are units. Let M be their least common multiple and put Z=sum_(d in D) 1/phi(d). We want a weight w on Z/M with additive Fourier support only on the nonzero reduced fractions a/d (d in D), equal to one on units. The unique least-mean-square weight is

    w(n)=Z^(-1) sum_(d in D) mu(d)c_d(n)/phi(d),     E|w|²=1/Z,

with c_d the Ramanujan sum. To prove optimality average any candidate over multiplication by units mod M. This preserves the constraints and cannot increase the norm. A multiplier-invariant weight is a sum of c_d's, orthogonal with norm-squared phi(d), and takes value mu(d) on units. Weighted Cauchy gives the formula and uniqueness. Since every allowed prime is a unit, this is an exact representation of its average by nonzero additive probes. When all squarefree d<=R coprime to 6 are used, Z is of order log R: the lower bound follows from positive density of squarefree integers coprime to 6 with 1/phi(d)>=1/d, and the upper bound from d/phi(d)=sum_(b|d) mu(b)^2/phi(b) and convergence of sum_b mu(b)^2/[b phi(b)].

Let S(a/d)=sum_n a_n e(an/d). The anchor and Cauchy give

    |S(0)|² <= Z^(-1) sum_(d in D) sum_(a mod d, (a,d)=1) |S(a/d)|².

For primes in an interval of length O(X), with weights bounded by O(log X), the [Montgomery–Vaughan large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) bounds the energy by O((X+R²) X log X). At R of order sqrt(X), the recovered bound for S(0) is only O(X), not O(sqrt(X)). The raw energy scale is attained in order of magnitude for nonnegative uncentered prime weights with total of order X, by the very same anchor inequality. Therefore a uniform large-sieve bound based only on magnitudes and support cannot reach GRH here.

The finite construction does exactly what the earlier unmarked transport could not: it keeps the shared mean and controls how it transfers into pair energy, optimally for the stated geometric model. The outstanding arithmetic step is a stronger **signed energy bound after the frequency window**. Neither a good spectral gap nor the sieve pins supply it by themselves.
