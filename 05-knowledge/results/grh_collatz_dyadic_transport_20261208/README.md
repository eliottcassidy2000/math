# Collatz dyadic branches: a cancellation theorem and its missing GRH coordinate

This follows the [deterministic marked GRH test](../grh_deterministic_frequency_marked_boards_20261208/README.md), the [signed mod-19 hexagon](../factorization_9_4_hexagon_19_20261208/README.md), and the [Collatz cylinder calculation](../pentagon_jacobian_collatz27_divisor_exchange_20261208/README.md). We obtain unconditional cancellation for a Collatz-transported prime read, but also prove why that read does not bound the untransported character stream required for Dirichlet GRH.

## 1. The two branches make a translation

Write C_eps(n)=n/2 for even n and (3n+eps)/2 for odd n, eps=+1 or −1. Every length-m parity word is a single residue modulo 2^m. Indeed, if a word has a odd branch positions, adding 2^m to its starting point preserves the word and changes its end by the odd integer 3^a. Therefore the next bit toggles independently, giving the induction. Background: [Bernstein–Lagarias](https://websites.umich.edu/lagarias/doc/bernstein.pdf).

On Z/q with gcd(q,6)=1 the affine branches E(x)=x/2, O(x)=(3x+eps)/2 are permutations. Define U_g f=f composed with g and P=(U_E+U_O)/2. Although the two branch operators are unitary, reducing to their average loses information. The two mixed words E composed with O and O composed with E have the same slope 3/4 and constants eps/4 and eps/2. Their relative move is an output translation by h=eps/4. This is a two-step switching comparison rather than a long orbit assumption.

### A uniform polylogarithmic mixing bound

Set L=ceil(log_2 q)+1 for q>=5. For mean-zero f, with the uniform probability norm, there are absolute positive constants such that

    ||P^m f||_2 <= C exp(−c m/L^3) ||f||_2.

Proof. Let f_j=P^j f and D=||f||²−||P^(L+1)f||². The one-step deficit equals ||(U_E−U_O)f_j||²/4; hence ||f_j−U_E^j f||<=sqrt(jD) by telescoping and Cauchy. The four-word variance identity gives

    ||(T_h−I)f_j||² <= 16(||f_j||²−||f_(j+2)||²)

by retaining just the two mixed words, where T_h translates the argument by h. Summing for 0<=j<L and comparing f_j to U_E^j f gives

    sum_(j<L) ||(T_h−I)U_E^j f||² <= [64+4L(L−1)] D.

On Fourier mode k!=0 the left side equals sum_(j<L) |exp(2pi i k h 2^(−j)/q)−1|² times its spectral mass. Reversing those L indices gives repeated ordinary doublings of a nonzero address. Some address has circular distance at least 1/4 from zero: as long as its nearest absolute representative is below q/4, that distance doubles each step, starting at least 1/q. Thus the sum of multipliers is at least 2. Plancherel gives a relative norm-squared loss at least 2/[64+4L(L−1)] over L+1 steps. Iterate to obtain the bound. No Collatz convergence assumption enters. The qualification gcd(q,6)=1 matters; for instance mod 3 the odd map is constant, so uniform measure is not generally stationary.

## 2. Unconditional cancellation for the transported primes

Fix B>0, q<= (log X)^B with gcd(q,6)=1, a fixed smooth weight V supported on [1,2], and any mean-zero bounded endpoint reading f on Z/q. Choose m=floor(c0 sqrt(log X)) with a small absolute c0>0. Then

    sum_(p prime) (log p) V(p/X) f(C_eps^m(p) mod q)
      <<_(B,V) X ||f||_infty exp(−c_B sqrt(log X)/(1+log q)^3).

Explanation of the prime input. Partition primes by residues mod Q=2^m q. CRT and the parity bijection give independent coordinates: uniform unit start mod q and uniform parity word with first bit odd for the main term. Thus the endpoint read replaces f by U_O P^(m−1)f, averaged over the units. Its absolute mean is at most sqrt(q/phi(q)) times the corresponding L2 norm. The preceding bound absorbs this factor when q<=log^B X.

For the error, the usual zero-free-region proof of the PNT in progressions gives an error O_B,V(X exp(−kappa sqrt(log X))) per class at these moduli, with c0 small enough that summing Q errors preserves exponential saving. For details of the standard analytic inputs see [Montgomery–Vaughan, Primes in Arithmetic Progressions II](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) and [Bennett–Martin–O'Bryant–Rechnitzer](https://arxiv.org/abs/1802.00085). Here is why the growing factor 2^m causes no unhandled exceptional character. Use the smoothed explicit formula for each character with height exp(sqrt(log X)); the rapid decay of the Mellin transform makes the tail exponentially small. For nonexceptional zeros the usual zero-free strip at Q times that height gives the stated saving, times only polynomial logarithms by zero counting. Every real character's dyadic component factors through 8, so a primitive exceptional conductor dividing Q divides 8q. For q<=log^B X, Siegel's bound with exponent less than 1/(4B) makes its individual term exp(−Omega_B((log X)^(3/4))) relative to X. The constants can be ineffective. Removing prime powers costs O(sqrt(X) polylog X), which does not change the estimate. The theorem is far above square-root error; it is a cancellation law for the transported reading, not a bound on chi(p).

## 3. Which information the averaging discarded

There is an exact loss even before any prime estimate. Factor P=U_E(I+U_E^(-1)U_O)/2. The relative permutation is x -> 3x+eps/2, conjugate by translating its fixed point −eps/4 to multiplication by 3. On each even cycle of the multiplier, its alternating mode is killed, and those are all of the kernel. Thus the nullity is

    sum_(d|q, ord_d(3) even) phi(d)/ord_d(3).

The check gives one lost mode at 7, one at 19, and two at 37, for either sign. Keeping the parity tags instead gives an exact Pythagorean identity:

    ||f||² = ||Pf||² + ||(U_E−U_O)f/2||².

Iterating telescopes the deficits. Contraction of the unmarked stream is not cancellation of the full marked data.

On the arithmetic side the missed coordinate is equally concrete. For a primitive chi of odd conductor q and an odd residue r mod 2^m, the Dirichlet series of the restricted stream is, for Re s>1,

    sum_(n≡r mod 2^m) Lambda(n) chi(n) n^(−s)
      = (1/phi(2^m)) sum_(psi mod 2^m) conjugate(psi(r)) (−L'/L)(s,chi psi).

This is character orthogonality on the odd residues; the parity-word bijection simply permutes those residues. The trivial dyadic character gives the original L(s,chi) with its Euler factor at 2 removed (no new zeros in Re s>0). **Any zero-mean contrast of the parity words deletes that original term identically.** It can still contain poles from other twists, and it does not certify absence of a zero in the original character's stream. For zeta this same blind coordinate persists without any odd modulus to mix.

In short: the power-of-two branch structure gives a rigorous exponent saving for a different observable and a sharp description of what is discarded. An actual GRH proof must bound the trivial dyadic coordinate before discarding it, rather than infer a bound by running the mixed transport backwards. The replay checks the branch charts, spectral coverage and the exact kernel counts.
