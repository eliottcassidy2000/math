# Fault distance of the odd-prime oriented triangle register

The [prime-alphabet homometric boards](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e9ac204c3c6219b5dbfdb475f8210ec69a823d5b/sources/split-witt-prime-alphabet-homometric-triangle-register.md) read a phase g:F_p^r→F_p, g(0)=0, through its pair-indexed oriented reports g(a)+g(b)−g(a+b). For odd p and Q=p^r≥17, the **full ordered report bank** has exact Hamming distance **3Q−5** after modding out linear phases. Its minimum nonzero differences are precisely one changed nonzero point modulo linear functions. The order matters for faults: reports indexed by (a,b) and (b,a) are counted separately. This is not a claimed distance for the unordered or punctured bank.

## A majority argument at the one-point scale

For one phase difference write E for the number of failed addition tests and δ=E/Q². Assume 0<E≤3Q−5. For each x look at D_x(y)=g(x+y)−g(y). With y,z independent uniform, D_x(y)=D_x(z) whenever the two tests at (x+y,z−y) and (y,z−y) both pass. Each test address is uniform on F_p^r×F_p^r, even for fixed x, so the collision probability for D_x is at least 1−2δ. Its largest atom is at least that large (a sum of squared probabilities is at most the largest probability). Let m(x) denote this unique largest atom.

By the identity D_(x+h)(y)=D_x(y+h)+D_h(y), the three majority events hold simultaneously for some y since their total failure probability is at most 6δ<1 when Q≥17. Hence m is additive, thus F_p-linear. This is the usual [Blum–Luby–Rubinfeld self-correction](https://people.csail.mit.edu/ronitt/papers/selftestcorrect.pdf) applied with the explicit small-error threshold. If x is a site where g(x) differs from m(x), at least (1−2δ)Q tests in its row fail. Therefore the support t of g−m is at most
```
E/[Q(1−2δ)] ≤ (3Q−5)/(Q−6+10/Q) < 4 .
```

A report fails whenever exactly one of its three named points a,b,a+b lies in that support, with multiplicity of occurrences counted. The three incidence sets each have size tQ and each of their pairwise intersections has size t², so at least 3tQ−6t² tests fail. For t=2 or 3 that exceeds 3Q−5 at Q≥17. Thus t=1. If the changed point is w≠0, the union of its three incidence sets has size 3Q−3. The reports (0,w) and (w,0) cancel; (w,w) does not because p is odd. Every other report in the union fails, so the exact weight is 3Q−5. Such one-point phases occur in the linked board family.

Thus at Q=27 the ordered report bank has distance 76 (37 wrong replies or 75 erasures, or 2t+e≤75). This concerns the mathematical bank with separately fallible ordered reports, not joint faults in the two copies of a symmetric report.

## Independent small cases

Integer enumeration, using the gauge g(e_i)=0 on each standard basis vector, gives the same formula at Q=3,5,7,9. The minima and their multiplicities were (4,2), (10,24), (16,36), (22,16) respectively. For example Q=9 has 3^6=729 phases after gauge and its next weight is 34, not a binary line-code carryover. These finite checks do not establish the cases Q=11 or 13. No arithmetic gluing or simultaneous transport between primes is asserted.
