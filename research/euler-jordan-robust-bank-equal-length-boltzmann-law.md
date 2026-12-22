# Robust Jordan banks as synchronized strict partitions

Use Hadamard's exact colored-partition bijection (8eb098afc4e9b376503362e8522b8503ec0d3707), for fixed redundancy b>=3. Put c=b+1 and q=exp(-epsilon). Summing over certificate size d gives

    Z_c(q)=sum_(d>=0) (1+q^(d+1)) [q^(d(d+1)/2)/(q;q)_d]^c.

The bracket is the generating function of strict partitions with exactly d parts. Thus the synchronized geometric model has c independent strict partitions conditioned on equal lengths, with an extra optional initial-block bit of weight q^(d+1).

## Exact asymptotic as q tends to one

Let P(q)=product_(j>=1)(1+q^j). Under the independent strict-partition Boltzmann law, the length D=sum_j B_j with independent B_j of success probabilities q^j/(1+q^j). Its mean and variance satisfy

    mu=(log 2)/epsilon+O(1),
    sigma^2=1/(2 epsilon)+O(1).

Then

    Z_c(q)/P(q)^c ~ (3/(2 sqrt(c))) (epsilon/pi)^((c-1)/2).

In the normalized joint-bank law, the certificate size has a Gaussian limit:

    sqrt(2 c epsilon) (d-(log 2)/epsilon) -> N(0,1).

The optional 1 bit tends to probability 1/3, independently of the limiting centered certificate size. In unnormalized form, using the elementary Euler--Maclaurin estimate log P=pi^2/(12epsilon)-(log 2)/2+O(epsilon), the mass generating function is asymptotic to

    (3/(2 sqrt(c))) 2^(-c/2) (epsilon/pi)^((c-1)/2) exp(c pi^2/(12epsilon)).

This is a grand-canonical (Boltzmann) law. No coefficientwise or fixed-mass asymptotic is asserted.

## Proof

Euler's strict-partition decomposition gives the length-d probability p_e(d)=q^T_d/[(q;q)_d P(q)]. The mean and variance follow by integral comparison of the decreasing functions (1+exp(x))^(-1) and exp(x)/(1+exp(x))^2, whose integrals on [0,infty) are log 2 and 1/2.

For clarity a local limit estimate follows directly from Fourier inversion. The centered characteristic function has log expansion -sigma^2 theta^2/2+O(sigma^2 |theta|^3) near zero by summing independent Bernoulli logs. For all theta in [-pi,pi] its modulus is bounded by exp(-2 sigma^2 sin^2(theta/2)), using |1-p+p exp(i theta)|^2=1-4p(1-p)sin^2(theta/2). After substituting theta=t/sigma this provides an integrable Gaussian majorant, and the local expansion converges pointwise. Dominated convergence of the Fourier integrals gives uniformly in d

    sigma p_e(d)=phi((d-mu)/sigma)+o(1),

with phi the standard Gaussian density, and sup p_e(d)=O(1/sigma). This handles the infinite Bernoulli sum by absolute convergence at every fixed epsilon.

Now Z_c/P^c=sum_d (1+q^(d+1)) p_e(d)^c. On bounded standardized windows this is a Riemann sum; q^(d+1) tends uniformly to 1/2. Outside such a window, sigma^(c-1) sum p_e(d)^c is bounded by a constant times the Bernoulli tail probability, at most O(1/A^2) outside A sigma by Chebyshev. Let A grow. The remaining integral is (3/2) integral phi^c=(3/2)(2pi)^(-(c-1)/2)/sqrt(c). The same proof restricted to a standardized interval gives the new variance sigma^2/c under synchronization, and the two optional-bit weights converge to 1 and 1/2 separately. Euler--Maclaurin on log(1+exp(-x)) has constant -log 2/2, and integral pi^2/12 by expanding the absolutely integrable alternating exponential series.

## Numeric check

For c=4,5,6,8 and epsilon=0.1,0.05,0.02,0.01,0.005, sum the length-d terms after subtracting c log P, truncating at epsilon*d=8 and epsilon*j=45 in the product. Normalizing by the stated asymptotic yields respectively at epsilon=.005: 1.00073136,1.00116933,1.00160051,1.00245296. This is a convergence check, not a proof of a rate.

## Three archive transfers

- [Optimal Gilbreath parity-bank partition limit](https://github.com/eliottcassidy2000/math/commit/2a244c535b9486f5f9f96b49a5321df4eac7f6d4) distinguishes sampling a width uniformly from sampling a bank uniformly. Here the equal-length conditioning and optional bit bias arise because actual named banks are counted.
- [MRB non-Gaussian law with Gaussian local tangents](https://github.com/eliottcassidy2000/math/commit/64fd19d399340995b742a7f2ac3407a68853e3a7) supplies the separation of global distribution and Gaussian local window. Here the Gaussian statement is proved with independent Bernoulli lengths and is not a transfer of MRB scaling.
- [Divisor Dynkin primitive tournament-necklace product](https://github.com/eliottcassidy2000/math/commit/513eb4081e625c5a3323c46968ec3763c52046ae) distinguishes a marked combinatorial expansion from its Euler product. Here the c products are linked by a shared length, so naive independent multiplication misses an exact polynomial factor.

This is an asymptotic for marked robust certificate banks, not A000568 itself or Gilbreath.
