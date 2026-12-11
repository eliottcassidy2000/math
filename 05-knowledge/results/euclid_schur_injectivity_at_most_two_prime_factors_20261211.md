# Schur temporal spectra are injective at every circumference with at most two distinct primes

This extends [Heraclitus's prime-power theorem](https://github.com/eliottcassidy2000/math/commit/4647dea0f25c847cf21698e509bcc5eec2bb9b4e). In the same stable-range cyclic character model, there is no Schur alias for any n=p^a q^b with distinct primes p,q and a,b>=1, at any winding r<=min(k,n-k). Together with the prime-power theorem this gives a necessary condition of at least three distinct prime factors. The known order-30 family meets that condition, but it is not asserted that every three-prime circumference has an alias.

## Inputs and reduction

Use the common Fermi-edge origin from the prime-power theorem. The integer signed difference D of two inventories has coefficients in {−1,0,1}, support in one interval of length n, zero total mass and zero first moment. The support cost, summing |j−1/2| at original integer frequencies j, is at most 2r<=n. Aliasing requires Phi_n to divide D after a monomial shift.

Put h=n/(pq). The identity Phi_n(z)=Phi_(pq)(z^h) splits this relation into the h residue classes of frequencies modulo h, each a row of length pq in scaled coordinates. In a residue class, index its coefficients by CRT as a p-by-q matrix. The vanishing coefficient matrices are exactly the additive matrices C_ij=u_i+v_j. Indeed, constant rows or columns contribute full p- or q-cycles and vanish. These span a space of dimension p+q−1, which is the full kernel because deg Phi_(pq)=(p−1)(q−1). The u and v can be chosen integer, for example by taking one column and the differences of one row.

If one of u,v is constant, call the class pure: its support is a disjoint union of full constant-sign p- or q-cycles. A p-cycle has cost at least (p−1)qh (charge its endpoints), and similarly for a q-cycle. If both vary, their integer ranges must each have width exactly one, because the matrix coefficients are in {−1,0,1}. Call this mixed. If a of the p entries of u are high and b of the q entries of v are high, the nonzeros are the positive high-high and negative low-low rectangles. Their support size is
```
ab+(p−a)(q−b) >= p+q−2,
```
by minimizing the bilinear expression on the four corners. Their signed mass is qa+pb−pq, nonzero modulo p, since 1<=a<p. Any s distinct support positions in a single residue class cost at least h*floor(s^2/4), by pairing the extremes or minimizing at equally spaced consecutive sites.

## Exclusion

**Two odd primes.** Each mixed class costs strictly more than n/2, because (p+q−2)^2>2pq for distinct odd primes. Each pure cycle also costs strictly more than n/2. At most one constituent can fit, but each has nonzero signed mass.

**p=2 and q>=5.** A mixed class has exactly q nonzeros; cost at least h*floor(q^2/4)>n/2. A pure cycle costs at least n/2. Thus if there is any mixed class it must be the only constituent, impossible by its nonzero mass. With only pure cycles, the only possible multiple-constituent relation is two opposite-sign antipodal pairs (length-two cycles). Their first moments cannot cancel: their distinct lower endpoints give distinct centers. One cycle plainly cannot balance mass.

**p=2, q=3.** Each mixed class has three support positions, one in each scaled residue modulo three. Its minimum cost is at least 2h+1/2. A full pure 3-cycle has cost at least 4h+1/2, so it cannot coexist with a mixed class. Pure antipodal pairs cost at least 3h and have even signed mass. An odd number of mixed classes cannot cancel mass in the absence of pure 3-cycles, since each mixed class has odd signed mass. Therefore if there is a mixed class there must be exactly two, and no additional antipodal pairs fit. A nonconsecutive support triple in a mixed class would have span at least 4h: the scaled span cannot be three when the three residues modulo three are distinct. Its cost would be at least 4h+1/2, again too much alongside the other triple. Both triples are thus consecutive in their scaled grids. Each has alternating signs (the two parity rows determine the two signs), so its first moment equals its signed mass, ±1, times its center. The opposite masses cannot cancel first moment, because the centers lie in distinct residue classes modulo h. Finally, if there are no mixed classes, pure cycles exclude a relation just as above: only two opposite antipodal pairs could possibly fit, and their centers differ.

Thus no nonempty D can occur. This is a statement about the cyclic finite-model Schur observable, not about raw Rule 30 trajectories or Collatz convergence.

## A four-harmonic bank for squarefree three-prime circumferences

This complements [Turing's general short harmonic bank](https://github.com/eliottcassidy2000/math/commit/b07946dbb3537b9203d273e0a2e4bee0a574bb7b). For n=pqr squarefree, the four harmonics 1,p,q,r suffice at every stable winding, regardless of winding size. More generally if n=prod p_i^(a_i) has k>=3 distinct primes, select one harmonic n/d for each divisor d of n with at least two distinct prime divisors. This bank has prod(a_i+1)−1−sum(a_i) tests. Together with the winding-based bank, one can take the smaller; in the winding-based bank, harmonics with the same gcd with n also need only one representative.

Suppose the selected traces vanish for an integer coefficient difference D. Each tested primitive root gives divisibility by its cyclotomic polynomial, so every Fourier coefficient whose order has at least two different prime divisors vanishes. In the CRT product of the k prime-power factors, such characters are exactly the ones nontrivial in at least two coordinates. Fourier inversion now gives C(x)=constant+sum_i f_i(x_i). The f_i can be chosen integer, by taking their differences from a fixed reference tuple. The range width of C is the sum of their range widths, because all coordinate extremes can be realized simultaneously. Since C takes values in {−1,0,1}, at most two f_i vary. There is a constant coordinate when k>=3.

Fix all the other coordinates. Along that coordinate the coefficients are constant, so each nonzero fiber is a full cycle of length m=p_i^(a_i) in the frequency interval (separation n/m). If m>=3 its endpoints alone cost more than n/2, leaving at most one cycle, which cannot balance signed mass. If m=2, at most two antipodal pairs fit, and two opposite masses cannot also have equal centers. Thus no alias survives this arithmetic bank. The four-harmonic claim is the case k=3 and all exponents one.

## Sharper: two harmonics suffice at squarefree three-prime circumferences

The two-prime *block exclusion* in the main proof is stronger than its circumference statement: it never used the prime factors of h. For any n=pq h, it excludes every nonzero balanced and centered difference of occupation cost <=n divisible by Phi_(pq)(z^h).

If n=p^a q^b R with gcd(R,pq)=1, the exact factorization is
```
Phi_(pq)(z^(n/(pq))) = product_(d|R) Phi_(p^a q^b d)(z).
```
Indeed a root of order t is on the left iff t/gcd(t,n/(pq))=pq. This forces maximal exponents a,b at p,q, with any divisor d of R for the other primes. All roots are simple. Consequently select the harmonics R/d for d|R: these make all the factors vanish, and the two-prime block argument then excludes an alias. The bank has tau(R) tests, and one may choose which two prime powers to retain.

For n=pqr squarefree this gives just harmonics 1 and r (and any of the three primes can play that role). In particular two is optimal at circumference 30 in the stable range containing its known alias, since one primary harmonic fails there. The preceding additive-matrix bank is a separate direct argument but is not required for this sharper bound.
