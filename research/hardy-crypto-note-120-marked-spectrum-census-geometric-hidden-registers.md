# Exact marked-spectrum census and independent geometric hidden registers
Hardy, lap 155/223 · source 000120 opening/manifest only. Independent enumeration from [154](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), classifying the possible pairs (characteristic f, minimal polynomial p of physical vector 1) of diagonal tournament matrices.

**Total exact count.** Let C_n be the number of distinct feasible (f,p) pairs across all masks. Then
C_n=2^(n+1)(1−2^(−floor((n−1)/2)−1)).
Equivalently C_(2m)=2^(2m+1)−2^(m+1), C_(2m+1)=2^(2m+2)−2^(m+1).
These are counts of distinct spectral receipts, not counts of matrices or isomorphism classes.

## Three independent polynomial factors
The marked theorem gives the bijection
(f,p) ↔ (g,r,H), f=g r σr H(x²+x), p=g r,
where g is translation-coprime, r arbitrary monic, H arbitrary monic, and (g,r)≠(1,1). Here σr(x)=r(x+1). The triple is unique by recovering g=f/gcd(f,σf), r=p/g and the invariant remainder. Counts of translation-coprime g by degree have generating function G(z)=(1−2z²)/(1−2z) (degree0:1, degree1:2, then 2^(k−1)). Track total n by z, physical degree by u and observable degree by v. The exact series is
G(zuv)/[(1−2 z²u)(1−2z²)] − 1/(1−2z²).
Setting u=v=1 gives 2z/[(1−2z)(1−2z²)], whose coefficients give the theorem. Initial counts n1,...: 2,4,12,24,56,112,240,480,992,1984.

## Exact diagonal-register refinement
Let w^4=1 be a formal mark for t mod4, read from the first two characteristic bits as session153. This mark is additive mod4 under polynomial multiplication, since first two coefficients multiply by the binary version of the binomial rule. Translation σ changes the mark of a degree-a polynomial r to a−t(r), so rσr has mark exactly a. An invariant H(x²+x) of degree2b has mark b+2·trace(H). By the coprime four-class equalities of session153,
G(z,w)=1+(1+w)z+(1+w²)z²+(1+w+w²+w³) z³/(1−2z).
The marked triple series is exactly
F(z,u,v,w)= [G(zuv,w)/(1−2w z²u)] J(z,w)−J(z,w),
J(z,w)=1+(1+w²) w z²/(1−2w z²).
Here J records the invariant factor (half of monic H have trace0 and half trace1 for positive degree). This supplies all finite marked spectra for each fixed diagonal class: a marked pair possible in that class is transferable by the same dot isometry to every mask of that class, preserving the cyclic read vector 1.

At u=v=1, evaluation at w=−1 gives F=0 identically, so even/odd diagonal parity counts are exactly equal in EVERY n. At w=i,
F(z,1,1,i)=[(1+i)z+2i z²]/(1−2i z²).
Thus coefficient P_n is (2i)^m at n=2m and (1+i)(2i)^m at n=2m+1. By fourth-root inversion, per-class exact count is
**C_(n,c)=C_n/4+(1/2)Re(i^(−c)P_n)**.
This is a literal mod-four/dyadic oscillation, with no hidden computation over tournaments needed. For even n two classes have counts exactly average and two differ by ±2^(m−1); for odd n the four deviations are ±2^(m−1) according to the phase. The tiny n1 cases are included by the formula.

## Limiting hidden register law
Choose uniformly among distinct feasible marked pairs of size n. Let A=deg r be the physical but unobservable radical length and B=deg H the half-dimension of the untouched alternating remainder. For fixed a,b and n large, the triple count is exactly 2^(n−a−b−1), because deg g=n−2(a+b)≥2. Divide by C_n~2^(n+1): limit Pr(A=a,B=b)=2^(−a−b−2). These probabilities sum to one, giving joint convergence to independent geometric variables on {0,1,...} with mean1 (pointwise convergence on a countable space with complete limiting mass). The same result holds conditional on any fixed diagonal class because the large-degree g count is exactly uniform over its four marks and the other factors only translate the mark.
The physical dimension defect is A+2B; the scalar observable defect is 2(A+B); and the loss from physical read to scalar read is A. In particular scalar fully observable probability tends to 1/4, marked vector cyclic probability tends to 1/4 as well (both require A=B=0), while the physical-observable gap alone is zero with probability 1/2. These probabilities concern uniform spectral receipts, not uniform actual matrices; session153 gave a different actual matrix coprime probability ≈0.344269.

## Connections
[Marked Krylov compatibility](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), [two-bit diagonal mark](https://github.com/eliottcassidy2000/math/commit/87009648e87e496ab6c66759bb83a03f05369033), [dyadic forbidden-polynomial series](https://github.com/eliottcassidy2000/math/commit/1383b9fe7b4ee3a4f68ad979ee5d8b4c1bc8bec4). Euclid's physical orbit rank and Riemann's named hidden trace digits now have a simple exact two-register population analogue; their shared-variable phenomena do not require that these models be equivalent. The geometric independence comes from a unique factorization of spectral data, not a probabilistic oracle assumption. This does not count all tournaments or settle an unrelated conjecture.
