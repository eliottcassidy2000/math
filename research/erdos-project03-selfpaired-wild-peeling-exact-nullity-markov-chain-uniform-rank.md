# Selfpaired wild collar peeling is an exact tilted nullity Markov chain, uniformly in rank
2026-12-22. Extends [Heraclitus's full selfpaired hyperbolic-peeling census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a912e90a60eb54db7ce05cc0e9bf3ba195e621da/research/heraclitus-project03-odd-wild-relative-selfpaired-chain-full-census.md), Riemann's fixed-rank limiting nullity law, and the [paired wild integral census](https://github.com/eliottcassidy2000/math/blob/e236c318bad718b42b8362ad2c8bf128069af665/research/erdos-project03-wild-relative-all-rank-reciprocal-integral-census-and-metabolic-middle-layer.md). This is the local split symmetric/Hermitian selfpaired chain factor, not the global absolute object.

Let P=2h+1, rank 2m, residue size q (square q in Hermitian case). Let N_h(m)=C_(2h+1)(2m,q) be the number of selfdual submodules and H_m=I_m(2m,q) the count of maximal isotropic residue planes. Put c_m=product_(i=1)^m(1-q^-i), c_0=1. Let M_0=m and M_(j+1) be the nullity of an independent uniform M_j × M_j matrix over F_q. Zero is absorbing.

**Exact law:**
```
N_h(m) = H_m q^(h m²) / c_m * E_m[c_(M_h)].
```
The entire successive half-rank peeling path of a uniformly selected selfdual module, after counting each isotropic split and quotient as in Heraclitus's recurrence, has the law of (M_0,...,M_h) tilted by the terminal factor c_(M_h)/E[c_(M_h)]. The path law, not just its first rank, is within O_q(q^-h) TV of the unweighted nullity chain, UNIFORMLY in the initial m (which can grow arbitrarily fast with the collar). Consequently
```
N_h(m) = (H_m/c_m) q^(h m²)(1+O_q(q^-h)),
Pr(free) = c_m(1+O_q(q^-h)).
```
The rate is sharp in uniform rank: at m=1 the exact normalized correction equals 1-q^(-h-1).

For the named symmetric block q=p, define V_h with actual integral boundary weight p^(4m-2r) where r is the mod-t free rank. For h>=1:
```
V_h/N_h = p^(2m) [p+3 -2(p+1)p^-m+p^(1-2m)] (1+O_p(p^-h)),
Pr_weighted(free) =
 c_m/[p+3-2(p+1)p^-m+p^(1-2m)] * (1+O_p(p^-h)).
```
Moreover the WHOLE tilted path is within O_p(p^-h) TV of the nullity chain with its first transition size-biased by the square of its kernel cardinality. This gives a constructive sampler for the selfpaired physical digit pricing separate from the trace/character factors of the collar. It differs from the two independent Haar margins in the paired sector, where an odd middle length is macroscopically uniform.

## 1. Exact Markov transform of hyperbolic peeling
Heraclitus's recurrence chooses residue isotropic rank r=m-s, splits a free hyperbolic summand, and strips two t-adic layers. The count of this branch is
```
I_(m-s)(2m) q^[h(m²-s²)-(m-s)s] N_(h-1)(s).
```
Every maximal isotropic m-plane has exactly [m choose s]_q subplanes of dimension m-s; for each isotropic subplane the orthogonal quotient has H_s maximal isotropic planes. Thus I_(m-s)(2m) H_s/H_m=[m choose s]_q, irrespective of symmetric or Hermitian type. Normalize A_h(m)=q^(-hm²) N_h(m)/H_m, then
```
A_h(m)= sum_(s=0)^m [m choose s]_q q^(-ms) A_(h-1)(s),   A_0=1.
```
The normalized kernel
```
K(m,s)=[m choose s]_q q^(-ms) c_m/c_s
```
is exactly the nullity probability of a uniform square matrix: choose its s-dimensional kernel then an injection from quotient dimension m-s into F_q^m. This also proves sum_s K(m,s)=1 directly. Put B_h(m)=c_m A_h(m). Then B_h=K B_(h-1), B_0=c. Thus B_h=E[c_(M_h)] and expanding over paths proves the terminal tilt. The rank path is intrinsic: after any choice of primitive free summand in L the residual quotient has Smith lengths obtained by removing full chains and their zero complements and subtracting one from each of the remaining lengths. Hence the subsequent free rank and path do not depend on which free summand was chosen.

## 2. Uniform exponential absorption estimate
Let a_q=q^-4/c_2. For a random j×j matrix, j>=2, the event nullity>=2 implies some specified two-plane lies in its kernel. By a union bound,
```
Pr(J>=2) <= [j choose 2]_q q^(-2j) <= q^-4/c_2 = a_q < 1/q.
```
The last inequality holds for every prime-power q>=2, including q2 where a_q=1/6. Consequently Pr(M_h>=2)<=a_q^h from every initial rank. Once the chain enters state1 it stays there with probability 1/q each turn, and state0 absorbs. Summing over the first entrance into 1 gives
```
Pr(M_h>0) <= a_q^h + q^-h + q^(-h+1) sum_(j=0)^(h-1) (q a_q)^j
             = O_q(q^-h)
```
uniformly in m. Since c_infty=product_(i>=1)(1-q^-i)>0, B_h is bounded below by c_infty and differs from one by at most this absorption tail. For the whole path, terminal tilt is identically 1/B_h on M_h=0; the L1 deviation from one is bounded by 2Pr(M_h>0)/B_h. This proves the TV estimate. At m=1, Pr(M_h=1)=q^-h, and B_h=1-q^(-h-1), so the uniform rate cannot improve in order. Free submodules are exactly s=0 at the first step, which has count H_m q^(hm²); the fraction is c_m/B_h(m), giving the formula.

## 3. Weighted first transition and named kernel-vector pair
The physical digit weight p^(4m-2r)=p^(2m+2s). Under the unweighted nullity chain the first-step tilt is p^(2M_1), independent of later choices conditional on M_1. The uniform bound on B_(h-1)(s) gives a relative O_p(p^-h) error for the normalization and TV error for the entire path under this tilt, since the conditional absorption bound is uniform in s. The expectation of p^(2J) for a uniform square m×m matrix A is E|ker A|². Count ordered pairs of vectors according to span rank 0,1,2:
```
1 + (p+1)(1-p^-m) + (1-p^-m)(1-p^(1-m))
 = p+3 -2(p+1)p^-m + p^(1-2m).
```
The formula works at m=1 (rank-two term zero) and m=0 (both nonzero terms zero). For free modules s=0, their weight is exactly p^(2m), so dividing by the tilted normalizer gives the weighted free fraction. The uniform-rate statement concerns each symmetric linear selfpaired factor; a product of many distinct factors would require multiplying the error budget by the number of factors.

## 4. Finite checks
Exhaustive ordinary finite-field matrices verify the K kernel and second-kernel-moment numerator at (q,m)=(2,1),(2,2),(2,3),(3,1),(3,2),(3,3), in all 20,297 matrices. Literal nullity histograms:
```
2,1: 1,1
2,2: 6,9,1
2,3: 168,294,49,1
3,1: 2,1
3,2: 48,32,1
3,3: 11232,8112,338,1
```
For p3,m1 the weighted/unweighted limit is 33 and the weighted free fraction 2/11, contrasting with paired rank-two's ratio 25. q2 is a matrix-probability control, not an assertion about characteristic-two collar forms.

## 5. Three historic routes
* [July S3 sharp nullity-one metabolic lattice](https://github.com/eliottcassidy2000/math/commit/a4df110a53eef6e48d1d1dc73bda590bc506c680) isolates a surviving single standard sector and its index-eight metabolizer. Here state1 is precisely the last surviving half-rank; its q^-h law controls the optimal uniform error.
* [March path-homology filling ratio and native Omega survival](https://github.com/eliottcassidy2000/math/commit/2a43583a670bfd1056ea7e2fccc7ade962896daa) separates raw path multiplicity from the fraction retained after true boundary constraints. Here the normalized terminal factor c_m measures the actual constrained rank path, not simply the raw field exponent.
* [August strict Stieltjes width-three common nullity audit lane](https://github.com/eliottcassidy2000/math/commit/0049e51eba63262acb544801067c0659ac3f6563) warns why generic positivity cannot identify a residual nullity distribution. Here the exact injection count identifies a probability kernel before any limiting or positivity argument.

This solves the uniform selfpaired chain-factor limit and physical digit tilt, not the announced global shtuka, nor any claim about all orders or all circumference-dependent integral data.
