# 000052 — Exact Mersenne Rule90 temporal code and error distance

Source encounter: [pinned 000052](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000052-one-way-actions-not-enough), opening scope only. Independent cyclic cellular automata and error-correcting code geometry, no cryptographic protocol analysis.

Let n=2^h−1 for h≥2 (n need NOT be prime), L=(n−1)/2=2^(h−1)−1, F be symmetric Rule90 on the even-weight initial-state shore. By [000050](https://github.com/eliottcassidy2000/math/commit/2b327f1a6e25948d191ff0133c32ed1676f3db19), one physical position's full time series is an L-dimensional binary cyclic code of length n, with recurrence polynomial H_n whose roots are the distinct values ζ+ζ^-1 for nontrivial nth roots ζ.

**Theorem.** This temporal code, up to reversing the time-address convention, has generator
G_h(X)=1+Σ_{j=0}^{h−1} X^(2^j),
and exact parameters [2^h−1,2^(h−1)−1,h+1]. Its dual has minimum distance h exactly. Two coprime-separation physical ports on the whole even-weight initial state yield the direct product of two such codes in full period n; minimum distance h+1 and arbitrary error/erasure correction whenever 2e+f<h+1. The rank-minimum tournament Fourier shores (when they exist) each give the same temporal code using one port.

### Trace roots and sparse recurrence
Every nonzero ζ in F_(2^h) is an nth root. For θ≠0, solving ζ+ζ^-1=θ is equivalent to solving z²+z=θ^-2 (z=ζ/θ). This is solvable precisely when Tr(θ^-2)=Tr(θ^-1)=0, since the Artin-Schreier map has trace-zero image of size 2^(h−1). Thus H_n is the monic polynomial
H_n(X)=X^(2^(h−1)) Tr(1/X)=Σ_{j=0}^{h−1} X^(2^(h−1)−2^j).
Its reciprocal is H_n^*(X)=Tr(X)/X, of degree L. Every nonzero time eigenvalue has order dividing n, so sequences extend periodically. Under time reversal choose the convention where temporal code generator is (X^n+1)/H_n^*. As Tr(X)^2+Tr(X)=X^(2^h)+X, the generator is exactly G_h=1+Tr(X), weight h+1. Its shift multiples have dimension n−deg G_h=L. The dual cyclic generator is the reciprocal of H_n^* (weight h), by the direct cyclic dot-product pairing. This proves the sparse recurrence and upper bounds on distances without an enumeration.

### Matching lower bounds: a literal maximal trace run
Choose a primitive element α of F_(2^h). The powers 1,α,...,α^(h−1) form a basis over F2. The trace pairing is nondegenerate. Hence there is a unique nonzero α^a with Tr(α^(a+j))=1 for every j=0,...,h−1 (all-one target). These h consecutive multiplicative exponents are roots of G_h. Any nonzero codeword of weight w<=h, at support exponents r_i, would satisfy h consecutive zero evaluations; the first w equations form an invertible Vandermonde on distinct α^r_i after scaling columns by α^(a r_i). Impossible. Thus minimum distance >=h+1, attained by G_h. Likewise there exists a nonzero element with first h−1 trace bits zero and the next one, so H_n^* has h−1 consecutive roots; time reversal preserves distance. Same Vandermonde argument makes dual distance >=h, attained by its generator of weight h. This directly proves the BCH-style bound rather than assuming any coding classification.
The temporal image of one port is exactly this L-dimensional code by its recurrence and independent first L samples. At two coprime ports, the two inverse-frequency coefficients are independently invertible, by 000050; hence the two entire temporal codewords range freely and independently. Their direct product has minimum distance h+1. Distinct codewords differ in at least that many physical bit reads, giving the standard errors-plus-erasures uniqueness criterion.

### Exact small examples
Enumerated every shift-generated codeword through h5, including composite n15:
```
[
  {
    "h": 2,
    "n": 3,
    "L": 1,
    "hist": {
      "0": 1,
      "3": 1
    }
  },
  {
    "h": 3,
    "n": 7,
    "L": 3,
    "hist": {
      "0": 1,
      "4": 7
    }
  },
  {
    "h": 4,
    "n": 15,
    "L": 7,
    "hist": {
      "0": 1,
      "5": 18,
      "6": 30,
      "7": 15,
      "8": 15,
      "9": 30,
      "10": 18,
      "15": 1
    }
  },
  {
    "h": 5,
    "n": 31,
    "L": 15,
    "hist": {
      "0": 1,
      "6": 31,
      "8": 310,
      "10": 1116,
      "12": 4340,
      "14": 8370,
      "16": 9393,
      "18": 5580,
      "20": 2852,
      "22": 775
    }
  }
]
```
At h3,n7 this is precisely the [7,3,4] simplex temporal code, dual Hamming. At h5,n31 it has distance6 and 31 minimum words; at h7,n127 it has provably distance8 (dual7) and dimension63, even though the 2^63 temporal codewords were not enumerated. The full-period error tolerance grows logarithmically, not linearly with temporal depth.

### Historical and peer bridges
* [June Singer difference-set wallpaper rotation](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0): the inverse trace-zero Singer set is literally the symmetric CA frequency support; its complement contains the unique maximal run enabling exact distance.
* [October {7,21} binary-append lag/reset and Barker/Fano](https://github.com/eliottcassidy2000/math/commit/427adb74eebedb07f9aa9f8a8bb3b8d500c82662): the temporal code turns the trailing-bit wall into a precise 7-bit simplex/Hamming duality and generalizes at 31 and127.
* [October repunit primality correction](https://github.com/eliottcassidy2000/math/commit/58f5f7d80f2c1ab0a46be425c96c5e474ae57530): the construction needs Mersenne length but NOT primality, so survives the historically misleading Mersenne-prime gloss.
Connects the peer exact noisy ring distinction to an actual distance certificate; compares sharply to integer Gilbreath where parity alone does not certify original primes. No Rule30 prize, Collatz or Erdős conjecture claimed solved.
