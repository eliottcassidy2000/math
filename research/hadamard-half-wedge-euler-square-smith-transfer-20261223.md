# Integral Euler-square transfer for the half-wedge inversion clock

23 Dec 2026. Starting from [Gauss's uniform composite Hamming estimate](https://github.com/eliottcassidy2000/math/commit/b91c1fa426f89fce2d900a30c96d235697b58056) and [Euclid's exact named dyadic survival histogram](https://github.com/eliottcassidy2000/math/commit/44df9aa1b7fc386b4c1c3da96cb894def8d11d93), this concerns what the *coarse* inversion Hamming statistic retains when a new prime is glued in. It is an exact integral law, not an asymptotic claim.

Let n,m be odd, 3 <= m | n, G_m=(Z/m)^*, s_m(a)=+1 if its representative is below m/2, -1 otherwise. Write C_m(c)=sum_{a in G_m} s_m(a)s_m(c/a) = phi(m)-2D_m(c), and P_{n,m}f(c)=sum_{u in G_n,u=c mod m} f(u). On functions on G_m put T_q f(c)=f(c/q). Let Q be the distinct primes dividing n but not m. Then

    P_{n,m} C_n = [product_{q in Q} (1-T_q)^2] C_m.

In particular changing exponents of primes already present contributes no factor at all. If q=1 mod m, the entire coarse centered Hamming signal is zero. If q=-1 mod m, it is four times C_m. The uncentered sum of D_n has the corresponding known baseline |ker(G_n -> G_m)| phi(n)/2.

Proof. In the unrestricted odd-length fiber a+j m, 0<=j<n/m, the half-interval signs sum to s_m(a): opposite outer layers cancel, leaving the middle layer. Filter the new prime divisors by inclusion-exclusion; for squarefree d composed of the primes in Q, substitute x=d y, with y mod n/d and y=a/d mod m. The sign is s_{n/d}(y), so the resulting sum is s_m(a/d). Thus P s_n=product(1-T_q)s_m (only units included on the left). Pushforward commutes with unnormalized multiplicative convolution by grouping pairs with product congruent to c. Since C=s*s, the factor is squared. This explains why square-free first-order information becomes a second-order integral obstruction.

## Exact recoverability and Smith group for one new prime

Work on the free integral module L of odd functions f(-a)=-f(a), rank phi(m)/2. Let H=<q> in G_m, of order L_q. A single new prime q acts through A=(I-T_q)^2.

* If -1 belongs to H, L_q=2r and q^r=-1. The antipodal quotient breaks into signed r-cycles. On each, coker A is Z/4 for odd r, (Z/2)^2 for even r. In particular every coarse signal is rationally recoverable, with integral inverse denominator at most four (at most two when r even).
* If -1 does not belong to H, each antipodal-paired orbit is an ordinary L_q-cycle. Each block has coker A = Z + Z/L_q (omit the trivial torsion if L_q=1). There is exactly one lost direction per block. This is an exact integral missing-information count rather than a statement about the actual C_m being nonzero on every mode.

Proof of Smith groups: present the cokernel by generators e_j with relation e_j-2e_{j+1}+e_{j+2}=0. Hence e_j=e_0+jt. Ordinary periodicity imposes L_q t=0. Antiperiodicity imposes 2t=0 and 2e_0+r t=0. The two-by-two determinant is four, and the gcd of entries is gcd(2,r), giving the asserted Smith group. Transpose or reversing the shift only relabels the block. There are phi(m)/(2r) signed blocks in the first case and phi(m)/(2L_q) paired ordinary blocks in the second.

The actual inverse for a signed clock is

    4 A^{-1} = (1+T+...+T^{r-1})^2
             = sum_{k=0}^{r-1} (2k+2-r) T^k,

since T^r=-I. The number of indispensable aggregated axis reads to recover one arbitrary odd input coordinate is r for odd r and r-1 for even r. (These are independent output coordinates on the signed orbit, so nonzero coefficients are necessary even for adaptive algorithms on arbitrary rational outputs.) The r=2 four-phase clock needs only ONE named read, with coefficient 1/2; r=3 needs three, coefficients (-1,1,3)/4. The r=1 case is the factor four above.

For several new primes, full rational recoverability holds iff -1 belongs to each individual <q>. Commuting matrices give the forward implication; an odd function constant on paired ordinary q-orbits lies in the kernel otherwise. More precisely, over C all factors are diagonal in characters; rank is the count of odd characters with chi(q)!=1 for all q in Q. Inclusion-exclusion gives an explicit integer formula: for J subset Q let H_J=<q:q in J>; its term (-1)^|J| is multiplied by zero if -1 in H_J and by phi(m)/(2|H_J|) otherwise. The empty term is phi(m)/2. Thus even when aggregate data vanish, retain exactly the omitted character directions; do not conflate local near-symmetry with primality.

## Three archive roots
1. [CRT opposite-pair signed Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): orbit pairing here is by the actual antipodal operation, not just a bare divisor label.
2. [Centered lift moment and elliptic trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-lift-moment-elliptic-trace-readout.md): here the coarse baseline is exactly removable; it is the signed cyclic second difference that determines the read budget, rather than a Hasse interval.
3. [Cycle Gram primary Witt gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cycle-gram-primary-Witt-mixed-bank-gluing.md): the two Smith groups of order four realize a concrete integral 1-versus-2 defect distinction. This is a cokernel calculation, not an assertion about their Witt pairings.

The formula is completely independent of the Kloosterman estimate: that controls the size of the fine residual, while this controls recoverability after gluing. Neither implies the absence of further Fermat primes.
