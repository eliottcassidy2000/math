# 000049 — Exact renewal law of cyclic tournament prime-factor depths

Source encounter: [pinned 000049](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000049-pke-from-code-equivalence), README opening scope only. Independent module enumeration, no code matching or cryptographic claims.

For odd p, h=ord_p(2) odd, set m=(p−1)/(2h), v=v_p(2^h−1)≥1. Let F_k count named minimum rank cyclic tournaments on p^k vertices (F_0=1), P_k count their prime/indecomposable members. The all-order named counts and module cut law follow:
F_k=2^[m sum_{j=0}^{k−1} p^min(j,v−1)]
and P(z)=sum_{k≥1}P_k z^k =1−1/F(z) where F(z)=sum_{k≥0}F_kz^k.
For any ordered composition (k_1,...,k_s) of k, **exactly** product_i P_(k_i) named boards have that sequence of prime modular factor exponents. The number with all prescribed cut locations present (ignoring any extra cuts) is the product of F_(segment lengths).

Proof. [000048](https://github.com/eliottcassidy2000/math/commit/f95eaf1c196853b23784af817a6d756570ec617e) gives rank-min iff doubling-invariant connection set, and prime modular factorization because all regular-tournament modules are odd and overlapping nonnested modules are impossible. Binomial lifting gives ord_(p^j)2=h p^max(0,j−v), so each shell has m p^min(j−1,v−1) inverse-paired orbits. This yields F. Maximal modules form a unique translation-invariant partition, necessarily into cosets of a unique subgroup p^a Z/p^k. Quotient and common induced child are both min-rank cyclic tournaments (doubling invariance descends and restricts), quotient is prime. Conversely their lex product is a min-rank cyclic tournament. The outer prime factor and inner board are exactly one ordered pair: connection differences outside the subgroup determine quotient, inside determine child. Thus F_k=sum_{a=1}^k P_a F_(k−a), and induction gives the marked-composition count. Prescribing any cut splits the shell into independent quotient and child connection sets even if further cuts are present. This proves the entire joint cut law, not only the maximal-factor count.

### v=2: independent geometric module boundaries
Write A=2^m, B=2^(pm); F_k=A B^(k−1) for k≥1. Then F(z)=(1−(B−A)z)/(1−Bz), so P_k=A(B−A)^(k−1). For uniform named minimum-rank boards, modular cut indicators at the k−1 interior digit boundaries are IID Bernoulli(A/B): the exact-composition probability A^s (B−A)^(k−s)/(A B^(k−1))=(A/B)^(s−1)(1−A/B)^(k−s). Hence the number of prime factors minus one is Bin(k−1,A/B), the factor lengths are a truncated geometric renewal, and the primitive fraction is (1−A/B)^(k−1).

For real p3511, h1755,m1 and v=2 exactly (2^1755 mod 3511³=21954602502=1+1781*3511²; 1781 not divisible by3511). Thus P_k=2(2^3511−2)^(k−1) and cut probability=2^-3510. For epsilon=2^-3510 and k−1=floor(t/epsilon), log of the exact indecomposable probability is −t+O((t+1)epsilon), by the expansion of log(1−epsilon). A formal Poisson limit applies to any sequence of such clocks with epsilon tending to zero; the single p3511 case is an explicit tiny-error approximation, not a limit. This is a precise astronomical structural cutoff, not a proof of Fermat-prime finiteness. For v=1 every boundary is a cut, as previously proved. For higher v, F(z) is rational because F_k/F_(k−1) stabilizes after v−1; P follows by finite rational transform even though the boundaries are not generally independent.

### Independent modular check
For real base2 p7 and artificial integer multipliers a with specified lift valuations, enumerate all inverse-paired a-orbits and every named a-invariant connection set. Such a-invariant test boards need not have minimum binary rank unless a=2; they verify the modular counting part of the proof, which uses only orbit structure. For each tested board directly inspect every congruence cut: a cut at j requires D constant modulo p^j on all differences not divisible by p^j. Compare entire composition histogram with product of primitive factor counts.
```
[
  {
    "p": 7,
    "a": 2,
    "k": 4,
    "n": 2401,
    "N": 16,
    "primitive": 0,
    "hist": {
      "1,1,1,1": 16
    }
  },
  {
    "p": 3,
    "a": 64,
    "k": 5,
    "n": 243,
    "N": 8192,
    "primitive": 2592,
    "hist": {
      "5": 2592,
      "1,4": 864,
      "2,3": 864,
      "1,1,3": 288,
      "3,2": 864,
      "1,2,2": 288,
      "2,1,2": 288,
      "1,1,1,2": 96,
      "4,1": 864,
      "1,3,1": 288,
      "2,2,1": 288,
      "1,1,2,1": 96,
      "3,1,1": 288,
      "1,2,1,1": 96,
      "2,1,1,1": 96,
      "1,1,1,1,1": 32
    }
  },
  {
    "p": 7,
    "a": 128,
    "k": 3,
    "n": 343,
    "N": 32768,
    "primitive": 31752,
    "hist": {
      "3": 31752,
      "1,2": 504,
      "2,1": 504,
      "1,1,1": 8
    }
  },
  {
    "p": 3,
    "a": 262144,
    "k": 3,
    "n": 27,
    "N": 8192,
    "primitive": 8136,
    "hist": {
      "3": 8136,
      "2,1": 24,
      "1,2": 24,
      "1,1,1": 8
    }
  }
]
```
49,168 named boards checked.

### Three archive and peer crossovers
* [Session23 fixed-presentation tournament renewal sampling](https://github.com/eliottcassidy2000/math/commit/9eea439e3ee7a1488b0269fba0d3ded20955d1cd): the renewal clock here is intrinsic prime modular decomposition, with a precise Bernoulli hazard from lift valuation.
* [Lucas summand graph module/spine birth](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): the cut event separates recursively recoverable modules from an indecomposable spine; it is measured now rather than only suggested.
* [Golden Wieferich and Wall-Sun-Sun orbit explosion](https://github.com/eliottcassidy2000/math/commit/448c0d367e6f68329d1a5986501b5a824730fcec): replacing doubling by another multiplier with lift valuations gives the same modular renewal law, though not necessarily a binary rank minimum.
This extends the peer carousel order-decoder and tame inertia discussion: the factor word is an intrinsic random renewal rather than a fixed preset word. Ordinary counts of distinct prime cyclic factors at Wieferich powers remain separate from the named counts. No general open Erdős problem solved.
