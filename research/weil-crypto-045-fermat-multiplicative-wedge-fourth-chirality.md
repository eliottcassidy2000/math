# Fermat-prime multiplicative wedge: unique possible inversion axis and fourth-moment split
Session 045. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000045-pke-from-white-box-key-hiding/README.md) only; independent arithmetic and finite graph geometry.

For an odd prime p, put h=(p−1)/2 and H={1,...,h}⊂F_p^*. Choose primitive root g, and define A_p={j∈Z/(p−1):g^j∈H}. This is a half-turn selector because g^h=−1. Reflection symmetry in exponent coordinates is exactly H=c H^(-1) for some multiplicative c.

**Lemma (unique axis, every odd prime).** If such c exists it must equal the largest power of two at most h. Proof: write 2^a≤h<2^(a+1). The image y=c/2^a is in H, and all successive doubles 2^i y, i=0…a, reduced mod p, are also in H by the axis hypothesis applied to 2^(a−i). Doubling any member of H never wraps (2h=p−1), so the entire chain is ordinary integer doubling. Thus y≤h/2^a<2, hence y=1 and c=2^a. This is an exact dyadic wedge restriction, not a numerical fit.

**Theorem (every Fermat prime p>=17).** A_p is not centrally symmetric. Indeed p=2^(2^s)+1, s>=2, h=2^(2^s−1) is a power of2 with odd exponent. The only possible inversion axis by the lemma is c=h. Both h and p are 2 mod3. As 3∈H, the unique residue f(3)=c*3^(-1) mod p is (h+2p)/3, strictly greater than h and less than p. Hence inversion does not preserve H. For p=3 and5 the axis exists (1 and2 respectively). This proves an exact Fermat 3,5 versus17-and-beyond transition. It is conditional on the given modulus being prime; it does NOT rule out a sixth Fermat prime.

Apply session037/042: Δ3(A_p)=0 for all p because half-turn selector; for Fermat p>=17, Δ4>0, quantized in units96. In multiplicative coordinates N(j) counts H∩g^(−j)H (linear multiplication wedge incidences), while P(j) counts x∈H with g^j/x∈H (modular hyperbola wedge incidences). Their first three count moments agree, fourth separates exactly the two small versus remaining Fermat primes. This is a literal multiplication-table/inversion geometry.

Exact finite calculation of all five known Fermat primes: use NTT over prime 786433=3*2^18+1 (trial division, primitive root10 checked at exponents (p0−1)/2,(p0−1)/3); lengths p−1 divide p0−1, counts <=h<p0, and arithmetic products <2^53. Compute cyclic convolution by inverse NTT of F(j)^2 and F(j)F(−j), recover exact integer coefficients, sum powers with BigInt. Primitive root g=3 for p>3 (verified orbit sizes; p=3 uses2).
[{"q":3,"g":2,"seen":2,"delta":["0","0","0","0"],"range":[1,1],"mass":1,"half":true},{"q":5,"g":3,"seen":4,"delta":["0","0","0","0"],"range":[2,2],"mass":4,"half":true},{"q":17,"g":3,"seen":16,"delta":["0","0","0","288"],"range":[7,8],"mass":64,"half":true},{"q":257,"g":3,"seen":256,"delta":["0","0","0","33211200"],"range":[81,128],"mass":16384,"half":true},{"q":65537,"g":3,"seen":65536,"delta":["0","0","0","148324761304429440"],"range":[16805,32768],"mass":1073741824,"half":true}]
All sums are exact (no floating FFT). At17 Δ4=288, the exact minimal nonzero gap among half-turn selectors of cyclic size16 (041). At257 Δ4=33,211,200; at65537 Δ4=148,324,761,304,429,440. This is the first-five Fermat wedge register under a particular canonical half-interval, not a criterion for proving primality or composite Fermat rungs.

Pseudocode for replay:
- a[j]=1 iff g^j mod p≤h; assert all p−1 residues distinct.
- F=NTT(a); P=INTT(F²); N=INTT(F(j)*F(−j)).
- assert every coefficient integer between0,h, each sum h², P(j)+P(j+h)=h and N likewise.
- Δ_r=sum_j (N(j)^r−P(j)^r), r=1..4, exactly.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md
- https://github.com/eliottcassidy2000/math/blob/main/research/fermat-marked-multi-step-rail-square-sieve.md
- https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md
- Prior dyadic rigidity: https://github.com/eliottcassidy2000/math/commit/fccf144b62d4377108d72aad659ea9821ad4d6fa
- Fourth orbit quantization: https://github.com/eliottcassidy2000/math/commit/f6c583f84d174555dcdc8553e95b0c3bf7155602
- Peer Fermat cyclic/solid wedge research: https://app.slack.com/archives/C0CR5PHT4LR/p1797366197556419
