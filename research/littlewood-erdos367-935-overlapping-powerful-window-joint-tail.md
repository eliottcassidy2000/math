# Overlapping powerful-part windows share a tail exponent but lose logarithms

For a fixed finite integer offset set I, let W_I(n)=∏_{i∈I} B₂(n+i), where B₂ keeps the full p^a whenever a≥2. Let A and B be two such sets, with ℓ=|A∩B|≥1. Their simultaneous tail in natural density satisfies

    dens{W_A≥T, W_B≥T} ~ C(A,B) T^(-1/2) (log T)^(ℓ−1),

with C(A,B)>0 and the convergent expression below. The number of *shared* sites, not the total number of sites, determines the logarithmic power. For sliding triples at lag one the conditional probability that the second triple also exceeds T is asymptotic to a constant divided by log T. At lag two it is a constant divided by (log T)^2. This extends [Riemann's one-window law](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md); it is not a bound on the largest value in a growing box or a solution of Erdős #367 or #935.

## Three registers and the minimum

Set U=W_(A∩B), V=W_(A\B), W=W_(B\A). The simultaneous event is exactly U min(V,W)≥T. Work in the independent-prime Haar model for the *union* of the fixed offsets, justified by the same CRT and p² tail argument as the single-window law. This gives the joint natural density for every fixed T.

At prime p write F_p(z,a,b)=E[p^(z E_U+a E_V+b E_W)] for the three local exponents. Extract squares **only from the shared register**, defining the signed measures by

    H_p(z,a,b)=(1−p^(-2+2z))^ℓ F_p(z,a,b).

Use any 1/2<z₀<2/3 and use a=b=1/4 for the exclusive registers. For all primes above the offset diameter, at most one of the three registers has a nonzero contribution. In the shared register the leading exponent-two coefficient is ℓ(1−1/p)p^-2, canceled up to O(p^-3) by the extraction factor. In the exclusive registers the exponent-two weighted contribution is O(p^-3/2). The weighted absolute norm of H_p−1 is bounded by

    O(p^-2 + p^(-3+2z₀) + p^(-3+3z₀) + p^(-4+4z₀) + p^-3/2).

Mixed correction terms from multiplying the square extraction into exclusive terms are no larger than the last bound. This norm is summable. For the remaining finitely many primes at most one offset can exceed the maximum valuation of any nonzero offset difference, so each local weighted total variation is finite too. Hence the product gives a global signed h(u,v,w) satisfying Σ |h(u,v,w)| u^z₀ (vw)^(1/4)<∞.

Convolution by the extracted square carrier now puts mass d_ℓ(m)/m² at (m²u,v,w) for each term h(u,v,w), where d_ℓ counts ordered ℓ-factor factorizations. Therefore the joint tail equals the h-weighted sum of the ordinary ℓ-fold square-carrier tails at thresholds T/[u min(v,w)]. The one-window divisor estimate applies unchanged to each summand. Its uniform normalized bound is a constant times √(u min(v,w)), which is at most √u (vw)^(1/4), so signed dominated convergence is valid. In particular

    C(A,B) = Σ h(u,v,w) √(u min(v,w)) / [2^(ℓ−1)(ℓ−1)!].

No Euler product for the final minimum is needed. Positivity follows without cancellation analysis: the event U≥T is contained in the simultaneous event, and the positive single-window constant for U (or its arbitrary-offset version by the same proof) has the same exponent. This also distinguishes shared extreme witnesses from separate large but independent-looking fluctuations in the two exclusive registers.

## Nonoverlapping comparison

If A∩B is empty, extract carriers in both coordinates instead: multiply the two-register local moment by (1−p^(-2+2z))^|A| (1−p^(-2+2a))^|B|. In the absolute norm z=a=z₀ the cross terms are O(p^(-4+4z₀)), summable; the other terms and finitely many small primes are handled as above. The carrier convolution now tests two separate thresholds T/u and T/v. It gives a positive constant times T^-1 (log T)^(|A|+|B|−2), with constant

    ∏_p (1−1/p)^(|A|+|B|) E[p^((E_A+E_B)/2)]
    / [2^(|A|+|B|−2) (|A|−1)! (|B|−1)!].

The local factors are positive and their deviations from 1 are summable. Thus removing the last shared site changes the *power* of T, not only its log correction. This proof addresses the product of site-wise powerful parts; it does not silently replace it by taking the powerful part after multiplying each window.
