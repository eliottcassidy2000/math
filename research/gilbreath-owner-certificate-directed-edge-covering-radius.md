# The exact geometric packing cost of a prescribed owner bank

In the [near-sharp moving-hole verifier](https://github.com/eliottcassidy2000/math/blob/43d8bda5cf5725a71261df845b5f7c843141b6d1/research/gilbreath-moving-hole-near-sharp-cut-verifier.md), a site has an old and a new owner set. Here add a real restriction missing from the abstract model: sites must be **distinct offsets** in a finite interval and must have exactly the named owners on fixed residue switches.

Let the switches have pairwise coprime odd prime moduli p_i, with distinct old and new residues at each prime. At an offset, the owner signature in coordinate i is old, new, or neutral. For a signature σ let a_σ be the number of sites the bank wants with that signature. In a fixed interval I, legal simultaneous packing is possible *if and only if* every signature has at least a_σ offsets in I. In particular this is not a Hall matching with overlaps: signatures partition the integer line. This gives a separate geometric check before the min-cut step.

## Exact capacity, computed without expanding the full wheel

Let F be the coordinates with forced old/new marks, N the neutral ones, and let m_F be the product of the moduli of F. For each S⊆N and each of its 2^|S| choices of old/new signs, use CRT to solve the residues on F∪S, obtaining one class b mod m_(F∪S). Its count on [L,U] is
```
floor((U−b)/m_(F∪S)) − floor((L−1−b)/m_(F∪S)).
```
Sum these with sign (−1)^|S|. Inclusion–exclusion removes exactly the spurious owners on the neutral coordinates. In particular, writing W=|I| and
```
δ_σ = (1/m_F) ∏_(i∈N)(1−2/p_i),
```
the exact capacity differs from Wδ_σ by less than 3^|N| (or by zero when the full wheel divides W). Only signatures appearing in the bank need be checked. Exact offsets, if wanted, can be enumerated by binary-searching the prefix count, never inspecting the gaps between them.

## A local obstruction invisible to site count and cuts

For an ordinary transfer i→j the positive density has denominator p_i p_j before restricting other switches. In every interval containing a_σ different offsets with that signature, the span is at least (a_σ−1)p_i p_j, simply because both residues are fixed. This applies even if one drops every neutral check. Thus taking multiple copies of a directed cycle keeps the abstract certificate sharp but need not pack into the same window. In a full period the exact capacity per orientation i→j is ∏_(l≠i,j)(p_l−2), not ∏_(l≠i,j)p_l. If a switch uses modulus 2 with distinct residues, every signature neutral at that switch is impossible; for odd primes every abstract signature has positive density. These facts do not require that offsets be prime.

Once an exact bank has been packed, it can still fail to sit inside an admissible all-prime offset tape. The [Hensley–Richards bound as stated by Polymath](https://math.mit.edu/~drew/PrimeGaps.pdf#page=30) gives the independent span lower bound (1/2−o(1))k log k for k admissible prime offsets. In particular the mean gap is already forced to grow at least logarithmically in tape length, stronger than an elementary initial-wheel log-log bound. Neither check ensures actual consecutive-prime occurrence.

The abstract cut verifier and the offset-packing test retain different data: the former needs the visible-owner structure under switching; the latter needs the original named residue classes and interval. This note only combines them for validating a proposed exact signature bank, not choosing the globally optimal signatures or realizing a prime packet.
