# A genuine-prime adjacency test hidden from marked Gilbreath geometry

The [fourth-power chamber result](./cauchy-fourth-power-sampling-of-dyadic-golden-carry-chambers.md) samples every phase, but labels no actual prime. Here the prime is genuine, its location changes, and the displayed integer difference stencil and the entire small-prime test stay fixed. Displayed terms in this construction are rough composites, not consecutive primes or bounded almost-primes.

## 1. Exact switch at fixed absolute magnitudes

Let H be a fixed set of distinct even offsets of size r≥2, let e be a chosen even offset strictly between two consecutive displayed offsets, and let e' be even and outside the span, with e not in H. Assume H∪{e,e'} is admissible (omits a residue at every prime). For example H={0,6,12}, e=2, e'=14 works: mod 2 there is one class, mod 3 at most two, mod 5 at most four, and above 5 the set is too small to block all classes. The displayed half-gaps are 3,3 in both windows.

Take W to be the complete integer interval from the least to the greatest offset in H∪{e,e'}, including both e and e'. For each sieve cutoff B≥2 choose, for every prime l≤B, a residue a_l for the anchor x such that x+h avoids l for **every** h in H∪{e,e'}. Compare these two windows:

- Window A: x+e is prime, and every other x+j with j in W is composite.
- Window B: x+e' is prime, and every other x+j with j in W is composite.

In both windows the anchor has the **same prescribed residue** a_l at every l≤B. Thus the small-prime test is identical at every integer in the window, not just the marked entries. The displayed half-gaps, their full integer absolute-difference arrays, signs of the comparisons, and their binary/tournament encodings are identical. In one window a real prime lies in the watched gap; in the other there is no real prime inside the entire displayed range.

To construct A use one distinct guard prime q_j>max(B,diam W) per j≠e. Impose x≡−j mod q_j. This guarantees compositeness for all sufficiently large x, and never divides x+e since 0<|j−e|<q_j. The CRT combines guards with the a_l and yields a reduced residue class for the designated prime x+e. Construct B with e' as the unique unguarded offset in exactly the same fashion. This is an unconditional application of the prime number theorem in progressions; the two residue classes need not be identical at the private guards. It proves ambiguity for any specified fixed small-prime sieve and for the actual difference stencil, not just its parity.

Every finite positive integer half-gap stencil can first be made admissible by one odd dilation of its even offset set: take D=3 times the product of odd primes ≤r+2 and choose e=D h_i+2 inside the desired dilated gap, e'=D h_last+2. At odd primes ≤r+2 the r endpoints collapse to one class, and the two witness offsets are distinct or coincide in at most one additional class (both equal 2 mod these primes). At 2 all are even; above r+2 cardinality suffices. This choice of D is independent of B and of the phase. An already admissible joint set needs no dilation.

## 2. The switch survives a growing sieve and every golden carry chamber

For any fixed positive C,L, let B≤C log log X. Choose the finitely many private guard primes above max(B,diam W) in successive doubling intervals. The product of the small primes ≤B is exp(O(B)), and the private guard product is O_W((B+diam W+2)^|W|). Hence each CRT modulus Q is bounded by a fixed power of log X. For every interval J on the unit circle of width at least (log X)^(-L), both windows occur between X and 2X with

    {alpha(x+1)} ∈ J,  alpha=(sqrt(5)−1)/2.

Here is the quantitative input. For fixed powers bounding Q and H0, the frequency beta=h*alpha+t/Q with 1≤h≤H0, 0≤t<Q has Dirichlet approximant a/q with q≤sqrt X and |q beta−a|≤O(X^(-1/2)). The quadratic norm estimate applied to (qhQ)alpha−(aQ−qt) gives |q beta−a|≥c/(qhQ²). Therefore q≥sqrt X/polylog X. The classical [Vinogradov bound for logarithmically weighted prime sums, in Bhakta et al., The elliptic sieve and Brauer groups](https://doi.org/10.1112/plms.12520) yields O(X^(4/5)polylog X) for each nonzero frequency. Expand the residue-class indicator by additive characters; the 1/Q normalization cancels the number of these terms in the upper bound. The constant anchor shift between x and the witness prime rotates the test interval or multiplies a Fourier coefficient by a unit, with no cost. The bounded shifts at the ends of [X,2X] are also harmless.

Now apply the [Siegel–Walfisz estimate used in Green, Roth's theorem in the primes](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf) to the zero frequency, and the [Erdős–Turán inequality](https://cims.nyu.edu/~gunturk/improved.pdf#page=6) to the nonzero frequencies with H0 an arbitrarily large fixed power of log X. The latter applies to the positive log-p weights by rational approximation of weights (or directly by trigonometric majorants and minorants). For any fixed error power E, this gives weighted window count |J| X/phi(Q)+O_E(X/(log X)^E), choosing H0 large enough; E can exceed L plus the modulus exponent. Thus both windows exist. The [dyadic chamber lower bound](./cauchy-fourth-power-sampling-of-dyadic-golden-carry-chambers.md) gives length ≥c 4^(-s), so this holds simultaneously for all chambers through depth s≤D0 log_2 log X for any fixed D0 (choose L>2D0).

## 3. What really requires prime interdependence

The only label the construction replaces is genuine adjacency: it can switch one true prime on or off inside the putative gap without changing the small-prime wheel or a single displayed difference value. It cannot switch all displayed endpoints on simultaneously. That jump amounts to a prime-tuple lower bound, not single-prime distribution. In an ordinary fixed progression, the prime-tuples conjecture would switch on H with or without an extra e, guarding all unspecified offsets; that is a separate conditional observation, and does not by itself impose an irrational phase window. None of these bulk results pins the wall at the fixed prime 2. A proof of Gilbreath needs actual prime adjacency and its coupling to the anchored integer differences, rather than a randomness principle for freely translated shapes.

For context, single-prime phase uniformity does not imply stronger Poisson behavior when looking at pairs: [Walker, The primes are not metric Poissonian](https://arxiv.org/abs/1702.07365). That obstruction and the adjacency switch above concern different observables.
