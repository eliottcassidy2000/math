# Fermat orientation sheets: exact chord labels

**Result:** A chord between two primitive circle orientations reads exactly the prime-power blocks on which the two orientations agree. The chord to the reflected orientation reads the complementary blocks. This is a geometric refinement of the [primitive CRT sheet description](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md), not a proof that there are five Fermat primes.

## The chord identity

Let D be odd and let z=a+bi and w=c+di be primitive Gaussian integers of norm D. Write q₋=|z−w|² and q₊=|z−w̄|². Set u=a/b and v=c/d in Z/DZ; b and d are units there by primitivity. The signs in u²=v²=−1 are the local sheet bits. Then

    gcd(D,q₋) = gcd(D,u−v),
    gcd(D,q₊) = gcd(D,u+v).

In particular, the two chord gcds are complementary unitary divisors of D: they are coprime and multiply to D. No squarefreeness assumption is needed.

Proof: for each pᵉ exactly dividing D, u+v and u−v have product zero modulo pᵉ and cannot both be divisible by p. If u=v mod pᵉ then q₋=(ub−vd)²+(b−d)²=0 mod pᵉ. If u=−v mod pᵉ then q₋=(u(b+d))²+(b−d)²=−4bd mod pᵉ, a unit. Reflecting w exchanges the two cases. This argument only uses the marked local norm and also applies to primitive solutions in (Z/DZ)².

## Triangle and wedge consequences

Give each edge the set of prime-power blocks in its *reflected* chord gcd. The label on edge 13 is the symmetric difference of those on 12 and 23; equivalently each prime-power block occurs on zero or two edges of every triangle. This recovers a cut for every local orientation bit, including repeated prime powers. The log of the reflected-chord gcd is the weighted Hamming metric on the CRT sheets (and a pseudometric on circle points, since a quarter-turn preserves the slope). On unoriented sheets use the smaller of the two log labels.

A second unordered primitive orientation exists exactly when the Fermat number is composite, by the cited sheet description. Between distinct unordered sheets both chord gcds are proper and nontrivial, regardless of the signs or quarter-turns chosen. For Fermat D=F_n, n≥2, each prime factor is at least 2^(n+2)+1 (Euler's order restriction), so the ordinary chord length is at least sqrt(2^(n+2)+1). Pairing both orientations with even real and odd imaginary coordinates makes squared chords divisible by four, giving the stronger lower bound 2 sqrt(2^(n+2)+1) in that parity-fixed chart. This is a pairwise separation result, not an upper bound on the least offset or an existence theorem.

For F₅, the known orientation (65536,1) and the second (62264,20449) give squared chords 428826688 and 428908484. The respective labels have norms 6700417 and 641. Thus the older second-orientation witness gives exactly two complementary blocks when read by chords, not two independent witnesses. The paper-and-pencil identity was also replayed over all ordered parity-fixed primitive pairs for D in {5,17,65,325,1105,5525,71825,160225,4294967297}, 2016 ordered pairs including repeated prime-power cases.

**What would finish the proof:** construct a second *integral primitive* orientation for every n≥5. Local square-table filters are necessary conditions on proposed offsets, and chord labels impose exact compatibility once two orientations exist. Neither yields the required existence step.
