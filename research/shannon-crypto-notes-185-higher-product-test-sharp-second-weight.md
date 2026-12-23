# Exact second weight of the higher affine-product moment test

Circular pass 14/223. [Source 185](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000185-minimum-bisection-no-ptas) claims no PTAS for minimum bisection and uniform sparsest cut unless P=NP. Read introduction, parity setup and evaluation lemma; surveyed cut gadget. Its rank-one evaluation test uses a random product of TWO affine forms. The following generalizes that mathematical test to every product degree, with an optimal second weight. It is not a revised PCP or reduction proof; no formal build.

For d>=1 let Q_d be the space of F_2-valued functions on F_2^n given by multilinear polynomials of degree <=d (take n>=1). Given nonzero linear y:Q_d→F_2, define
p_d(y)=Pr[y(l_1…l_d)=1], with the l_i independent uniform affine functions. Let ev_z be ordinary point evaluation. Then
```
min over nonzero y p_d(y)=2^(−d), attained by ev_z;
min over y not an evaluation and nonzero p_d(y)=2^(1−d)(1−2^(−d)).
```
For d>=2 the minima are distinct. For d>=3 equality in the second minimum occurs exactly at ev_z+ev_z' with distinct z,z'. These assertions hold even when d exceeds n, since products still span Q_d and l²=l as functions.

## Proof
For d=1 every nonzero y has p=1/2; both displayed bounds coincide. The evaluation functionals are exactly those taking 1 to 1. For d>=2 consider the first-slot flattening l↦y_l on Q_(d−1), y_l(P)=y(lP). Its image H has dimension R>=1, and y_l is uniform on H. If R=1, the associated symmetric d-linear tensor is a nonzero pure power ξ(l_1)…ξ(l_d): writing it as ξ(l_1) times a tensor, symmetry successively forces each other slot to have the same factor. Since l²=l·1, taking an l with ξ(l)=1 forces ξ(1)=1. Thus ξ is evaluation on affine functions at a point and y is evaluation on products, which span Q_d.

For a nonevaluation R>=2. In H at most 2^(R−1) vectors are evaluations, since all evals take the constant 1 to 1 and a nonzero linear functional splits a vector space in equal halves (if identically zero there are none). Write b=2^(-(d−1)) and L=2^(2−d)(1−2^(-(d−1))). Inductively nonzero slices have probability >=b or >=L according as they are evaluations or not. Therefore
```
p_d(y)>= (1/2)b+(1/2−2^(−R))L >= (1/2)b+(1/4)L
=2^(1−d)(1−2^(−d)).
```
An evaluation has probability 2^-d. The sum of two distinct point evaluations attains the second bound: for every independent random affine form its two point values are independent fair bits, so the two products are independent Bernoulli(2^-d) and their XOR has the stated probability.

For equality at d>=3, R must be 2 and its image must contain two distinct evaluations (because L>b and the displayed lower bound is strict if there are fewer). Thus for affine l, y_l=α(l)ev_z+β(l)ev_z' for independent nonzero linear forms α,β. Choose h with h(z)=1,h(z')=0. By symmetry of the d-linear product tensor, evaluating on (l,h,h,1,…,1) and (h,l,h,1,…,1) gives α(l)=α(h)l(z). Similarly a separator for z' gives β(l)=β(h')l(z'). Nonzero implies the coefficients are both 1. The tensor is the sum of the two pointwise products; since products span, y=ev_z+ev_z'. This completes the classification.

## General marked affine flats
For F an s-dimensional affine flat, y=Σ_{z∈F}ev_z, a product test equals 1 only when the d random restricted affine equations l_i=1 have exactly one solution on F. For s<=d this occurs with probability
```
2^(s−d)∏_{i=0}^{s−1}(1−2^(i−d)).
```
Full column rank is necessary and sufficient for a unique solution once consistent, and the independent constant vector lands in the image with probability 2^(s−d). For s>d the test always vanishes, and indeed y kills all degree<=d functions. For s=d−1 and s=d the probabilities coincide; earlier successive ratios are 2(1−2^(s−d))>1. Hence higher-order affine blocks have a precise terminal saturation in this particular test.

At d=2 the sharp values are 1/4,3/8 as in source 185. At d=3 they are 1/8,7/32; at d=4 1/16,15/128. The exact ratio tends to two. This is an exact test-weight gap, not the final bisection gap.

Archive roots:
- [decimate-then-fill-frobenius-fibers.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decimate-then-fill-frobenius-fibers.md)
- [crossed-register-slope-resolves-integer-recovery.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-register-slope-resolves-integer-recovery.md)
- [cubic-apex-residue-names-without-a-start-mark.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-apex-residue-names-without-a-start-mark.md)
Frequency fiber completion shows why merely knowing an averaged correlation does not suffice: the actual image dimension and constant read are needed. The crossed register count keeps a discrete correction at a tie, mirrored by the one zero in a 2-dimensional slice image. Cubic-apex residue comparisons retain the hidden starting point; here the constant 1 functional separates evaluations from sums. No consequence for actual primes or Collatz is claimed.
