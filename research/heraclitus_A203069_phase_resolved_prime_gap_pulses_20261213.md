# A203069 as a phase-resolved prime and prime-gap observer

This extends the [verified sharp window and isolated-prime pulse](https://github.com/eliottcassidy2000/math/commit/d8dd131d0782519de8222ce4be5daaf051701f2d) and the [scalar second-order gap counts](https://github.com/eliottcassidy2000/math/commit/25ab5898eadad25fb7bcbff1a72bb366b360da4e). It keeps the address of every signed displacement, so it can distinguish residue effects that a scalar count loses.

Let d_n=a(n)−n. For |z|≤1 put
```
P(z;N)  = Σ_(3≤p≤2N) z^((p+1)/2),
T_g(z;N)= Σ_(3≤p≤2N, p+g prime) z^((p+1)/2)    (g=2,4,6),
```
where the sums run over odd primes p. Then, uniformly on this closed disk,
```
Σ_(n≤N) d_n z^n
= 2(1−z²) [P(z;N)
          + (1−z+2z²) T_2(z;N)
          + z(1+z) T_4(z;N)
          − z³ T_6(z;N)] + O(N/log³ N).
```
All arithmetic information in the displayed terms is returned at its original nominal displacement position, not shifted to the eventual greedy acceptance time.

**Proof.** Use the verified sharp window and the cluster/reset argument in the linked sources. A fixed-radius cluster of at least three primes contributes to only O(N/log³ N) affected positions by the fixed-tuple upper-bound sieve. Their weighted contribution is of the same order uniformly for |z|≤1 because |d_n|≤8. Finite endpoint windows cost O(1); include the upper endpoint prime pairs in the definition of T_g without adding a further asymptotic error. For a single prime p=2n−1, the displacement word starting at n is (2,0,−2), with generating polynomial 2(1−z²). For a cluster of two at gap 2,4,6, the actual polynomials before reset are 4(1−z⁴), 2+2z+2z²−2z³−4z⁴, and 2(1−z²), respectively. Subtract the baseline contribution 2(1−z²)(1+z^(g/2)) to get the three displayed corrections. For larger gaps the two pulses separate. The factor 1−z² reflects exact balance separately on the two parity shores for a complete reset packet.

## Residue consequences

For fixed q≥1, let r be a residue class. The leading term of the signed sum in that class is
```
Σ_(n≤N,n≡r mod q) d_n
= 2 Li(2N)/φ(2q) · (1_{gcd(2r−1,2q)=1}−1_{gcd(2r−5,2q)=1})
  + O_q(N/log² N).
```
A positive pulse comes from p≡2r−1 mod 2q; a negative pulse comes from p≡2r−5. Fixed finite prime divisors cost O_q(1), the pair corrections are O(N/log² N) by the upper-bound sieve, and the ordinary fixed-modulus prime number theorem in progressions gives the main term. Equivalently at z=exp(2πik/q) the leading Fourier line is 2 exp(πik/q)(1−z²)c_(2q)(k) Li(2N)/φ(2q), where c is a Ramanujan sum from summing the reduced residues.

In particular mod 3, classes 1 and 2 carry equal and opposite leading signals: +Li(2N) and −Li(2N), while class 0 has no leading signal. Summing all classes would lose this information. If positive and negative displacements are counted separately instead, the leading counts of +2 and −2 in class r are the corresponding residue-class prime counts, each up to O(N/log² N).

This is a translation to finite-phase prime and prime-pair signals, **not** an equivalence at the square-root scale: the sieve-controlled omitted clusters are much larger than that scale. It supplies no prime-pair asymptotic or GRH proof. Its relation to the [exact 224 seam](https://github.com/eliottcassidy2000/math/blob/db51a5d309bc0c995bb315910f334ca0e2e9d3c3/research/heraclitus_additive_seam_exact_224_affine_divisible_code_20261213.md) is that retaining phase/affine address information rules out aliases hidden by a single scalar count, not that the two systems are equivalent.
