# The Laguerre atoms are an exact log-distance Green system

In the Hardy space of the disk define S_tau(w)=exp[-tau(1+w)/(1-w)] for tau>=0. Its boundary modulus is one almost everywhere, S_tau S_sigma=S_(tau+sigma), and its value at zero is e^-tau. Thus the full coefficient streams of two atoms have the exact pairing
\[
\langle S_\tau,S_\sigma\rangle=e^{-|\tau-\sigma|}.
\]
Indeed for tau>=sigma multiplication by the inner function S_sigma is an isometry, so the inner product reduces to the constant coefficient of S_(tau-sigma). With tau=a log n this reads (min(n,m)/max(n,m))^a. It is literally the earlier Green kernel, not just an Airy-front approximation.

For ordered times tau_1<...<tau_N set r_j=e^{-(tau_j-tau_(j-1))}. Take E_1=S_(tau_1) and
\[
E_j=(S_{\tau_j}-r_j S_{\tau_{j-1}})/\sqrt{1-r_j^2}.
\]
These are orthonormal: E_j is orthogonal to every earlier atom by the exponential pairing. The exact energy of any weighted finite packet sum_j c_j S_(tau_j) is therefore
\[
\left|\sum_j c_j e^{-(\tau_j-\tau_1)}\right|^2+
\sum_{i=2}^N(1-r_i^2)
  \left|\sum_{j\ge i}c_j e^{-(\tau_j-\tau_i)}\right|^2 .
\]
The Gram determinant is the product of 1-r_i^2. Every newly ordered address contributes precisely one innovation, and its price is just the nearest preceding log gap. The associated Markov inverse is tridiagonal, obtained by applying E_j's adjacent differences and their transpose.

## A positive tail test

Let a>1/2, sigma>=1/2, tau_n=a log n, and take c_n=mu(n)chi(n)n^-sigma. The innovation coordinate of the infinite packet, wherever it is a Hardy-space vector, is
\[
b_i=\sqrt{1-((i-1)/i)^{2a}}\ 
       i^a\sum_{n\ge i}\frac{\mu(n)\chi(n)}{n^{a+\sigma}}
\quad(i\ge2).
\]
The first coordinate is the full convergent reciprocal Dirichlet sum at a+sigma. The existence of an analytic Hardy-space vector given by sum_i b_i E_i is equivalent to finiteness of the sum of the squared displayed innovations. When that sum is finite the vector equals 1/L(sigma+a(1+w)/(1-w),chi) near w=0 and then throughout the disk by continuation. To justify the near-zero identity, the partial packet coordinates converge to the written tails and are uniformly O(i^(1/2-sigma)) by the absolute estimate on the tails. On each compact subset of the a-scaled Cayley real part >1-sigma, adjacent-atom subtraction gives E_i(w)=O(i^(-1/2-a Re((1+w)/(1-w)))); for example factor S_(tau_(i-1)) and compare exp(-a log(i/(i-1)) (1+w)/(1-w)) with exp(-a log(i/(i-1))). The coordinate products are summable in this neighborhood, allowing termwise passage from the finite packets. If the sum is finite, the analytic Hardy vector therefore rules out all poles in Re s>sigma.

Conversely, under GRH the usual fixed-character Mertens bound sum_{n<=x}mu(n)chi(n)=O_epsilon(x^(1/2+epsilon)) gives b_i=O(i^(-sigma+epsilon)) by partial summation. For each sigma>1/2 these coordinates are square summable. Hence GRH is equivalent to this positive innovation-energy test at each sigma>1/2. At sigma=1/2 the energy diverges even if GRH is true: the reciprocal has a pole at an image of any critical-line zero, and an H2 function cannot have a pole there (evaluation at radius r has bound ||f||/(1-r^2)^1/2, strictly slower than a pole). If there is an off-line zero the stronger interior obstruction already forces divergence. This explains why keeping the full undamped critical energy cannot be the target.

The criterion does not estimate the signed Mertens tails. It gives a precise interface between the arithmetic packet, the continuous Green pairing, and the information actually new at each discrete address.
