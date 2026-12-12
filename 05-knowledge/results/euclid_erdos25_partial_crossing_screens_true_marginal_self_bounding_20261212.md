# Crossing palettes have the true quota threshold

The [partial-screen shared-degree detector](https://github.com/eliottcassidy2000/math/commit/1e78100981d8dfa9b445b5894ccb0b4a05abc562) can use the **actual** Haar mean, even for arbitrary crossing palettes and mixed prime-power cylinders. No independent palette comparison and no uniform lower bound on a screen's miss probability are needed.

Use k screens, with at most D screens matching any actual p-adic point at a specified prime, and with total marked prime mass at most L for each screen. Each row certifies at least αk different screens (α≥α_0>0) by matching prime-power cylinders whose moduli divide the row modulus. Activation is no earlier than that modulus. Let μ be the average true Haar probability of a screen matching at least once. If α≥μ+η for η>0, then uniformly in the integer cutoff
```
A(X)/X ≤ C_(D,L,α_0) exp(−c_(D,L,α_0) kη²).
```
This is a restricted #25 result.

## Haar main term without inflating residues

Let Z count the hit screens under Haar, truncating to whichever short cylinders are in the detector. Delete all marks from prime p and call the resulting count Z_p, a function of the other primes. Then 0≤Z−Z_p≤D; the lost screens are the ones uniquely witnessed by p, so ∑_p(Z−Z_p)≤Z. Thus Z/D is a self-bounding function of the independent Haar prime inputs. The [Boucheron–Lugosi–Massart entropy bound](https://projecteuclid.org/journals/electronic-journal-of-probability/volume-14/issue-none/On-concentration-of-self-bounding-functions/10.1214/EJP.v14-690.full) gives log E[(1+t)^Z]≤t E Z+O_D(kt²) for small t. In particular the linear term is at most kμt; it is not a comparison mean.

## The detector error needs no coin model either

Use the first marked prime in every selected screen I and the shared even Bonferroni truncation of order R from the preceding note. With S_i the short prime-hit count, that detector exceeds the joint hit indicator by at most 2^(−R−1) ∏_(i in I) S_i 3^(S_i). Since s≤2^s, it suffices to estimate E 6^(∑_(i in I)S_i). For each prime p let Y_p count its actual hits among I. It is in [0,D], so the secant bound gives
```
E 6^(Y_p) ≤ 1 + ((6^D−1)/D) E Y_p.
```
The Y_p are independent across primes and ∑ E Y_p≤L|I|. Thus the expectation is at most B^|I| with B=exp(L(6^D−1)/D). This uses actual prime counts; the palettes themselves need not factor at a prime.

## Integer cutoff

For clarity the same budget now reads: weight the selected subsets of at most J=ceil(2kt) screens by t^|I|. The summed detector dominates (1+t)^s/2 at a point with s short hit screens. Its Haar mean is at most exp(kμt+O_D(kt²)) + 2^(−R−1)(1+tB)^k. Take t=cη and even R=O_(D,L)(kt+1) with R log 2≥(B+2)kt; the case kt<1 is absorbed in the prefactor. Put M=J+R and Y=X^(1/(8M)). Truncate by the cylinder's actual modulus p^h≤Y. One detector slot has at most Y² choices for its physical congruence; products at each prime collapse to the deepest compatible cylinder or vanish. The signed CRT endpoint error is bounded by X^(−1)2^M Y^(2M)e^(kt), exactly as for prime residues.

Every activated witness bank uses at least αk/D different primes, so X≥2^(α k/D) unless there is nothing to count. At most 8M distinct prime witnesses can have their chosen prime powers exceed Y because their product divides the row modulus. Thus s≥αk−8DM≥(α−η/4)k by choosing c small. The same choice gives Y≥2 and endpoint error ≤X^(−1/2). Dividing the detector bounds by (1+t)^s/2 leaves the main exponent −3ktη/4+O_D(kt²), with the detector and endpoint errors exponentially smaller at scale kη². This proves the claim with arbitrary crossing palettes and any finite marked depths.

For a distinction between thresholds, use distinct large primes each carrying two crossing palettes of masses near 0.4 and 0.2. The true mean is near 0.30; the uniform-rate atom inflation with cap 0.4 gives mean near (0.4+1−√0.6)/2>0.312. A fixed quota of 0.305 therefore contracts with the true-mean bound even though that atom comparison does not establish contraction. The sharp kη² scale still follows from the independent-screen binomial example in the preceding note.
