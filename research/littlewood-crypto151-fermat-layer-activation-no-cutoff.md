# Every dyadic activation height occurs, whether Fermat numbers are prime or composite

Ordered session 192/223 · directory 000151-majority-superquadratic-formulas (manifest-only). Independent extension of 150, addressing the Fermat/Platonic cutoff distinction.

Write D=2^k n with n odd, and for an odd prime p define d_p=ord_p(2)=2^{h_p} o_p (o_p odd). A dyadic completion of n exists iff o_p|n for every p|n. When it exists, its unique minimal height is k_min(n)=max_{p|n} h_p, with k_min(1)=0. All larger k work. The proof is the componentwise divisibility condition d_p|2^k n. Thus an odd-order closure obstruction cannot be repaired by any number of purely dyadic refinements.

The complete odd part splits uniquely into k+1 coprime layers
n_0|2^n−1,
n_j|2^(2^(j−1)n)+1, 1≤j≤k,
where n_j is the product of full prime powers p^{v_p(n)} with h_p=j. This follows from the telescoping product for 2^{2^k n}−1 and pairwise coprimality of its odd factors: any common odd divisor would make a power of 2 both +1 and −1 modulo that divisor. Lifting the exponent assigns all original p-height to its unique layer. Minimality is exactly n_k>1 for k≥1.

**No finite dyadic height cutoff.** For every k≥1, take any prime divisor p of F_{k−1}=2^(2^(k−1))+1. Then 2^(2^(k−1))≡−1 mod p, so d_p=2^k. Consequently n=p^a has minimal dyadic activation height k for every a≥1. This uses neither primality nor squarefreeness of F_{k−1}. Even after all known Fermat primes are exhausted, composite Fermat rungs give exactly the same height witnesses.

For the prior 3→5 Moore/Platonic motif, this separates three statements: dyadic activation depth (unbounded), primitive prime existence at every Fermat rung (automatic), and the rung consisting of a single prime to the first power (the unresolved special property). Thus one must add a condition beyond parity or a finite order graph to prove exactly five Fermat primes. The signed tournament/Ferrers strata remain useful because the layer *partition* is exact, but cannot by themselves distinguish a prime rung from a composite one. Also connects the older p,p³,p²qr balance: multiplicities within one layer are freely variable even at minimal dyadic height.

No assertion is made about the actual number of Fermat primes.