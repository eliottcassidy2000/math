# The 64-clock adaptive cubic theorem has no small-prime cases

The [adaptive cubic proof](https://github.com/eliottcassidy2000/abstract-structures/blob/83a8e1c64e9b250481f1b4947ca8d8bd1587a6c2/research/lonely-runner-64-adaptive-cubic-all-characteristics.md) uses a cyclotomic determinant to show at least half the odd Fourier spectrum survives for p≥29, then replays the smaller primes. Exact division by the dyadic part of that same determinant, coupled with Frobenius orbit lengths, makes the spectrum argument uniform over every odd prime. No mask or small prime needs computer replay.

## A compulsory dyadic tax, at any power-of-two clock

Let M be a power of two, ζ a primitive 2M-th root, and F(X)=Σ_(i=0)^(M−1) f_i X^i with f_i=±1. Write F=S+2G where S=1+X+⋯+X^(M−1) and G has integer coefficients. At ζ, S(ζ)=2/(1−ζ). Consequently
     
    D=Norm(F(ζ))=2^(M−1) Norm(1+(1−ζ)G(ζ)).

Here Norm(1−ζ)=2. The final norm is odd: modulo 2, the cyclotomic ring is F₂[X]/((X−1)^M), and 1+(1−X)G(X) is a unit as one plus a nilpotent. In particular the odd quotient E=D/2^(M−1) is nonzero. Complex Parseval and AM–GM give

    |E| ≤ M^(M/2)/2^(M−1).

At an odd prime p, if r frequencies are killed then p^r divides E by rank defect of multiplication on the cyclotomic algebra. Moreover r is a multiple of d=ord_(2M)(p), since every orbit of Frobenius on the primitive roots has exactly d elements. In particular, with b=log_p(M^(M/2)/2^(M−1)),

    r ≤ d floor(b/d).

This is stronger than either the rank bound or the orbit constraint alone. It also gives a direct criterion for the singleton to be *nonzero at every primitive root*: it suffices that p^d>M^(M/2)/2^(M−1).

## Application at M=32

Here |E|≤2^49. At p=3 and p=5 the orbit length is 16, and already 3^32>2^49. Thus neither can kill more than 16 frequencies. At p=7 the orbit length is eight, and 7^24>2^49. For every odd p≥11, 11^17>2^49, so there cannot be 17 vanishing frequencies even without the orbit roundoff. At least 16 of the 32 odd frequencies survive in every odd characteristic.

For completeness, why this is sufficient: for odd target k and odd support S with more than 16 elements, S meets k−s−S for any s∈S. If |S|=16 and k is outside S+S+S, then k−s−S is exactly the complement of S in the odd coset for all s∈S. Hence S is invariant under its differences and must be a single odd class modulo 4. But f²=1 forces at least one opposite pair r,−r in S by Fourier convolution; no odd class modulo 4 contains such a pair. Thus k is a triple sum. The two-dimensional Fourier transform of the cubic shift table then has a nonzero triple product. When the singleton test vanishes, repeated offsets give only singleton translates, so at least one genuine cubic is a witness.

This is a pointwise finite-clock certificate, not a fixed three-cubic bank and not the continuous Lonely Runner conjecture.

## Archive connections

- [A localized Vandermonde budget](https://github.com/eliottcassidy2000/math/blob/e89af5ec9fe113a652599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md) motivates first extracting the unavoidable fixed-prime contribution before pricing a variable prime.
- [Period-37 noisy permuted wires](https://github.com/eliottcassidy2000/math/blob/eb9a07777485472b2672433070e1b1de1053e1f5/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md) supplies a different setting where all physical losses come in whole orbit blocks.
- [Mixed-grade logarithmic torsion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6a7f6b1effeb359fe8a372c4062cdf411ba80484/research/project03-generic-mixed-grade-quotient-complete-torsion.md) separates a compulsory per-coordinate clearing cost from the information actually available in the quotient. Here the compulsory contribution is exactly dyadic.
