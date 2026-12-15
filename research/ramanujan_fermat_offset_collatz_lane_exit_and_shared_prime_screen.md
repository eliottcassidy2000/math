# Fermat offsets leave the signed sixth lanes; a true Collatz clock shares one sieve factor

Let M=2^L=S², L even, and call 0<h<M a square offset if D(h)=1+2Mh−h² is a square. The integer sixth lanes are h=24k+ε, ε=±1: the congruences h≡ε mod8 and h≡ε mod3 together give h≡ε mod24. The table reduction (h−ε)/6 is 4k; taking its odd part is not the actual forward Collatz operation. Keep both dynamics.

## Exact exit from the signed table

At each odd p|h−1, D/M≡2; at each odd p|h+1, D/M≡−2. Both extend modulo the full power dividing the neighbor. Thus the plus lane is impossible: 3|(h−1) and 2 is nonsquare mod3. For the minus lane write k=2^r u with u odd, k>0. For either sign,

    D(h) = 2Mh − 48 k(12k+ε).

Within the collar k≤(2^L+1)/24<2^(L−4) when it is nonzero. Hence r≤L−5, and the two terms have unequal valuations L+1 and 4+r. The latter must be even. Because L is even, a square forces r≤L−6, so dividing by 2^(4+r) and reducing modulo 8 leaves −3u(12k+ε). For ε=−1, r=0 forces u≡7 mod8; positive even r forces u≡3 mod8. On the other hand all prime divisors of u divide h+1 and must be 1 or 3 modulo 8, so u itself is 1 or 3 modulo 8. Therefore a surviving square offset necessarily has

    ε=−1, r≥2 even, u≡3 (mod 8).
    h+1=2^T w, T=r+3 odd ≥5, w=3u≡1 (mod 8).

The k=0 positive offset is 1 and D(1)=2M is not a square. These conditions are necessary, not sufficient for an integer square. The original Fermat angular exclusion and sieve are not superseded. For example h=1055, k=44 passes the indicated split-prime and 2-adic screens, not necessarily the full square test. This is a one-step **exit** from the two-lane system: the normalized sixth read is odd and 3 mod8, not 1 or 7 mod8.

## Multiplication-table alternation is asymmetric

Apply archive [THM-4792](../01-canon/theorems/THM-4792-two-sheets-mod-odd-m-merged-centre-reflections-unit-shift-and-alternation-classification.md), the criterion −1∈<2> in the odd residue group and its common 2-adic-order test. The odd part of h−1 is 12k−1≡7 mod8 with all primes 1 or 7 mod8. At least one is 7 mod8, where the order of 2 is odd. This sheet cannot alternate under any halving shift, at any prime-power precision. The odd part w of h+1 contains 3, which pins v₂(ord(2))=1. Alternation on this sheet holds exactly if every p≡1 mod8 dividing w also has v₂(ord_p(2))=1; all p≡3 mod8 already do. Raising prime-power precision multiplies the order by an odd p-power and cannot change the verdict. The two possibilities occur in the *necessary screen*: h=1055 gives w=33 and passes alternation, while h=4895 gives w=153 (including 17, where ord(2)=8) and fails. At the third neighbor h, the central sign choices are the exact idempotent e=(1+b)/2 in Z/hZ for b²=D(h), since b²≡1 mod h; e=1 or 0 on each full odd prime-power component. They are not a Jacobi symbol.

This uses precisely the marked/stabilized distinction in the [old eight-bit archive](../05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md). Real Clifford stabilization [Atiyah–Bott–Shapiro, §4 and §6](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) is an actual degree-eight theorem. It does not erase the differing units' orbit obstructions, or imply an arithmetic return after eight steps.

## The true forward clock and a uniform shared-root sieve

For the accelerated odd Collatz map U(x)=(3x+1)/2^v₂(3x+1), follow h=2^T w−1. For j≤T−2 every preceding odd step has valuation one, and

    h_j=U^j(h)=2^(T−j) 3^j w−1.

Indeed the odd inputs stay −1 mod4 along this segment and U(x)+1=3(x+1)/2. If any h_j stays in (0,M) and j≤T−5, it is again in the minus lane, but its 2-adic Fermat screen passes only for even j: v₂(h_j+1)=T−j must be odd, and at these even j the odd part 3^j w is again 1 mod8. Thus no consecutive steps in this segment can both be square offsets. This is an actual Collatz itinerary statement, not the sixth read. It neither guarantees a return at step two nor requires a second Fermat orientation.

Fix s distinct allowed even times J, let T≥max(J)+5 be odd, and vary w over any interval of length H. Requiring square offsets at all s times has uniform upper bound O_J(H/(log H)^((s+1)/2)) for H large, with implied constant independent of T and of the Fermat rung. Outside 2 and 3, the minus-two restriction is the **same** forbidden root w=0 at all times, whenever (−2|p)=−1. For the plus-two restriction, the s distinct roots are (2^(T−j−1)3^j)^(-1) mod p whenever (2|p)=−1. For fixed J collisions are possible only at a finite set independent of T, since after factoring the common invertible power of 2 the relative slopes are (3/2)^j. Discard those primes and primes ≤s+1. The local numbers of deleted classes, in order p≡1,3,5,7 mod8, are 0,s,s+1,1. Their mean (s+1)/2 is the dimension by the prime harmonic sums in these four congruence classes. An interval CRT count for every squarefree modulus is H times the product of its local densities, with error bounded by the number of deleted-residue words. The [standard Selberg upper-bound sieve, Theorem 21.1](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf#page=257), or an upper fundamental lemma at a sufficiently small fixed power of H, gives the bound. The clock is uniform in T because the discarded primes and all remaining local deletion counts are. At two even times the exponent is 3/2, not 2: the second clock tick adds just one new half-density filter. This is an upper bound on simultaneous candidates, not an existence or independence claim.

In the old one-eighth wedge the reflection required a marked affine carry (see [table and spectra](../05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130/README.md)); here the mark to retain is the shared root on the h+1 sheet. Counting its occurrences without identifying the root would incorrectly charge it at each return.
