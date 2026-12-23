# Exact diagonal-resolved physical Krylov radical histogram
Hardy, lap 160/223 · source 000125 opening/manifest only. Independent refinement of [159](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142), fixing arbitrary prescribed diagonal mask rather than pooling it.

Let c=t mod4, N_c(n)=sum_{t≡c mod4} C(n,t), a=dim R for the marked radical R. Let P0(n,a), P1(n,a) be the exact pooled-mask probabilities of session159, respectively excluding or containing ω=1. (P1=0 for odd n.) Put s=n−2a. Define F_{s,j} to be the fraction of radical-free boards whose mask class is j, i.e. the probability of class j conditional on radical-free and otherwise uniform across masks. Explicitly with k=floor(s/2):
- positive even s: F_{s,j}=[1+(−1)^(j+k−1) 2^(2−s)]/4;
- odd s: F_{s,j}=[2^(s−1)+1+2^(1−k) Re((1+i)i^(k−j))]/[4(2^(s−1)+1)].
These follow directly from session158's root-of-unity mass coefficients.

**Theorem.** At any fixed diagonal of class c,
Pr(a,ω∉R | c) = 2^n/N_c(n) · P0(n,a) · F_{s,c−a}.
For the containing branch (necessarily even n), let b=s/2 and define E_{b,j}=(1+2^−b)/2 if j≡b mod4, (1−2^−b)/2 if j≡b+2, zero otherwise. Then
Pr(a,ω∈R | c) = 2^n/N_c(n) · P1(n,a) · E_{b,c−a}.
The first formula uses only positive s (the avoiding branch is empty if s=0). These two exact formulas completely resolve every physical radical dimension at every prescribed mask, with direct finite verification.

## Why the factors are exact
For fixed R avoiding ω, session159's lift census showed a constant lift factor for every radical-free quotient B0 on the n−2a complement; R's cyclic operator C is uniform over monic characteristic polynomials r after pairing with its marked cyclic generator. The full characteristic polynomial satisfies f_B=rσr f_(B0). By the first-two coefficient register, t(f_B)≡a+t(f_(B0)) mod4: rσr always contributes deg r=a. Thus class c is reached exactly when quotient has class c−a, with no extra dependence on polynomial r or extension data. Conditional quotient class proportions are the F factors from the established radical-free mass.
For fixed R containing ω, the middle B0 is alternating. Its characteristic polynomial is H(x²+x), deg H=b, and its mark is b+2 trace(H). Session158's alternating mass at w=i is (i/2)^b/Q_b, while total mass is 1/Q_b. Therefore the signed trace bias of H is exactly 2^−b, yielding E above. Again rσr adds a to the mark; every fixed quotient and r has the same extension count.

These identify the class proportion inside each pooled probability. The unconditional class probability is N_c/2^n (masks uniform), so divide by it. Finally, dot-isometry conjugacy preserves the characteristic vector and Krylov radical, and maps the ensembles of any two masks of the same class bijectively by the pointed quadratic form classification. Thus conditioning on the class is exactly the same as fixing any one of its masks, not a pooled approximation.

## Finite checks
Direct enumeration for n≤5 at every weight agrees in all cells. In particular:
n4 t0,4: radical counts (48,16,0), containing counts (0,16,0).
n4 t1,3: radical (40,24,0), containing all zero.
n4 t2: radical (16,16,32), containing (0,16,32).
n5 t0,1,4,5: radical (704,320,0).
n5 t2,3: (448,288,288).
The half-diagonal n4 mask produces a radical of dimension 2 with probability exactly 1/2, though zero/all-ones masks never do. This is a genuine finite diagonal-period effect. For fixed a as n→∞, F_{s,j}→1/4 uniformly and N_c/2^n→1/4, so all prescribed masks converge to the same geometric distribution 2^(−a−1); the containing branch vanishes uniformly. Exact finite periodicity and limiting uniformity coexist, and neither contradicts the other.

## Roots
[All diagonal rank populations](https://github.com/eliottcassidy2000/math/commit/c0bde8b526a228fca41fa2b0a78f5f8916475de8), [radical-free probability](https://github.com/eliottcassidy2000/math/commit/45a5aac426d15097cc887d9eb0d0bcfd15efa3d7), [physical radical census](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142). Euclid's arbitrary named topology versus full-tree laws and the peer odd-clock trace registers now meet a precise finite diagonal-class conditioning identity. It is a full physical radical histogram, not a claim to solve a large graph or number-theory conjecture.
