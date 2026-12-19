# The even-power recursion has an elementary logarithmic gain on a fixed orbit

Let r≥2 be even and let B_r(n) keep each exact prime power of n whose exponent is at least r. The [published even-threshold recursion for Erdős #367](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean#L176-L197) already yields lower exponents arbitrarily close to r/(r−1). If one keeps the small-prime carry, the *same fixed-seed orbit* yields
    B_r(N)B_r(N+1) ≫ N^(r/(r−1)) (log N)^[1 − log(2)/((r−1)log r)]
infinitely often. For r≥4 the logarithmic exponent is positive, but is weaker than [the known full logarithm via Pell](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/erdos367-log-gain-on-an-already-full-neighbor.md). The distinction is an elementary proof from one predetermined orbit, with an exact persistent-prime calculation.

Choose a fixed odd z₀>1 congruent to 1 modulo every odd prime dividing r, and let z_(j+1)=2 z_j^r−1, N_j=z_j^r−1. Then
    N_(j+1)=4 z_j^r N_j H_r(z_(j+1)),    H_r(w)=sum_{i=0}^{r/2−1}w^(2i).
For every prime p|r, z_j²≡1 mod p, and for p=2 the square is 1 mod 8. Lifting the exponent gives v_p(H_r(z_j))=v_p(r/2). Hence every stage contributes the exact p|2r valuation of 2r in its carry 4 H_r. The integer (2r)^L times the product of z_j^r over 0≤j<L divides N_L. For L large enough it is r-full, and N_L+1=z_L^r is itself r-full.

Write e_j=log(1−1/(2z_j^r)); growth of z_j makes ∑|e_j| finite. Summing the exact recurrence of logs gives
    r ∑_{j<L} log z_j = [r/(r−1)](log z_L−log z₀−L log 2−∑_{j<L}e_j).
Also log z_L ≍ r^L for the fixed seed (divide the log recurrence by r^L and sum, obtaining a positive finite limit). Thus the marked divisor product is comparable to N_L^(r/(r−1)) times ((2r)·2^(−r/(r−1)))^L, giving exactly the logarithmic exponent above. It is zero at r=2, as required by B₂(N)B₂(N+1)≤N(N+1).

There is also a sharp fixed-prime boundary for this particular carry. If an odd p outside r ever divides H_r(z_j), then z_j^r=1 mod p and z_(j+1)≡1 mod p. All later z remain 1, so every later H_r is r/2 mod p and p never divides this carry again. Thus every fixed finite prime bank outside 2r contributes at most an orbit-dependent constant to the retained carry. Any stronger improvement of this particular fixed orbit would have to count primes appearing at changing stages, rather than an overlooked persistent congruence at a fixed prime. No upper bound for the actual full parts or general #367 is claimed.
