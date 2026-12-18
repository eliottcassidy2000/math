# The sharp left-chamber Gilbreath probe counts Delannoy paths

This refines the [componentwise least uniform left-minus-right drive](https://github.com/eliottcassidy2000/math/blob/d34e2903cd225d7d24894e961a879e6cc8abe693/research/weil-gilbreath-two-boundary-sharp-left-chamber-drive.md) for observing the [two exact strip boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md). It is a chamber cost, not a lower bound for adaptive or differently signed drives.

## Exact peak and leading constant

For strip width k≥2 and height bound H≥1 let A(z)=(1+z)/(1−z). Weil's even-index envelope is B_i=H binom(k+i,i+1) for even i and zero for odd i, used through i=k−2. Its generating function before truncation is H((1−z)^(-k)−(1+z)^(-k))/(2z). Multiplying by (1+z)^k therefore gives the exact unconstrained probe
```
x_t = (H/2) [z^t] A(z)^k
    = (H/2) (D(t,k−1)+D(t−1,k−1)),    1≤t≤k−1,
```
where D is the Delannoy count (east, north, and diagonal steps) and D(-1,b)=0. Indeed, Σ_t D(t,b)z^t=(1+z)^b/(1−z)^(b+1). This identifies the weights with actual paths rather than an exponential majorant. The coefficients increase, by convolution with the nondecreasing coefficients of A. Thus the last useful probe is the peak M_k. Any prescribed input residues modulo Q add at most (Q−1)2^k to the peak by the componentwise rounding construction (Q2^k for strict signs). In particular the fixed-Q leading constant is unchanged.

Let ρ=√2−1. Make a probability law by assigning mass [z^j]A(z) ρ^j/A(ρ) to j≥0. Its mean is 2ρ/(1−ρ²)=1, and variance is √2, obtained by differentiating the mean by log ρ. The span is one and the law has an exponential moment. For the sum of k independent copies, Fourier inversion gives probability (1+o(1))/√(2π√2 k) at k−1: near angle zero the centered characteristic function is 1−√2 θ²/2+O(θ³); away from zero its modulus is bounded below one. Since A(ρ)=1/ρ, this gives
```
M_k ~ H · (√2−1)/(2√(2π√2)) · (3+2√2)^k/√k.
```
Compare [Pemantle–Wilson's Delannoy example](https://www2.math.upenn.edu/~pemantle/papers/p1.pdf), where the same base arises for diagonal path counts. If only O(log² X) input heights are permitted, a uniform observer in this chamber with H≥1 can use width at most (2 log log X + (1/2)log log log X)/log(3+2√2)+O(1). Even that necessary budget does not establish the chamber on an actual prime tape.

## Prime-power widths and a Fermat quotient

Take H=1, with no rounding, and write M_k=x_(k−1). At k=2^r, v₂(M_k)=r exactly. At k=p^r for an odd prime p,
```
M_(p^r)/(p^(r+1)) ≡ −2 q_p(2) (mod p),
q_p(2) = (2^(p−1)−1)/p.
```
In particular the valuation is r+1 unless p is a base-2 Wieferich prime, when it is at least r+2. This is an arithmetic of the probe, not a statement about consecutive primes.

For a_n=[z^n]A^k, logarithmic differentiation gives n a_n=2k Σ_(j≥0) a_(n−1−2j), omitting negative indices. At n=k−1 with k=2^r only a_0 survives mod 2 because A(z)^k≡A(z^k) mod 2. This proves the binary assertion after dividing a_n by 2. For odd p, use A(z)^(p^r)≡A(z^(p^(r−1)))^p mod p²: the first Frobenius congruence mod p lifts one digit when raised to p, and iteration gives the displayed congruence. The sum runs over odd indices between 1 and k−2. Mod p² only indices l p^(r−1), with odd 1≤l≤p−2, contribute. Their coefficients are those of A(z)^p. Applying the derivative recurrence at depth p and index l gives [z^l]A(z)^p ≡ 2p/l mod p². Finally Σ_(l odd, 1≤l<p) 1/l ≡ q_p(2) mod p: expand (2^p−2)/p via binomial coefficients mod p, and pair l with p−l. Dividing by n≡−1 mod p gives the formula.

Independent exact replays checked all useful coefficients through width 300 by Delannoy path recursion, and the congruence at 28 prime-power widths through 400. First normalized peaks for widths 2–8: 2, 9, 44, 225, 1182, 6321, 34232.
