# Random cubic overlap defects converge to two marked prime processes

2026-12-11 · Fermat S360. A continuous/discrete bridge for the opposed cubic clock. The randomness is uniform over shift pairs in an expanding CRT bank, not over a single fixed pair of integer shifts.

Fix a clock exponent E≥1 and reverse depth v≥2. Put N_y=3∏ p^E over split primes p≤y with p≡1 mod 3. Pick (a,b) uniformly modulo N_y subject to a≡1,b≡2 mod 3 and gcd(a,b,N_y)=1. The ring in [S358](fermat_higher_one_shallow_cubic_overlap_nilpotent_ring_20261211.md) has a free Eisenstein section and a finite additive torsion kernel. At each p label the two cubic roots once and for all (e.g. by the smaller positive residue). Let D_+,D_- be the orders of the torsion factors on the two marks, so the total order is D_+D_-. Set c=min(E,v−1).

**Result.** The two marked sets of active primes at locations log p/log y converge, on each compact subinterval of (0,1], to **independent** Poisson processes of intensity dt/(2t). Although each finite prime can choose at most one mark, that exclusion disappears in the limit away from zero. Jointly,

    (log D_+/(c log y), log D_-/(c log y))
        → independent generalized Dickman variables of parameter 1/2.

Their sum has the usual parameter-one Dickman law. Independently, the probability of no torsion at all is exactly ∏_(p≤y,p≡1 mod3)(p−1)/(p+1), asymptotic to a positive constant divided by log y. If E≥2 and v≥3, the probability of no nonzero product between torsion elements also has order 1/log y: the equal additive and multiplicative notion of a defect does not hold prime by prime, but their absence has the same exponent.

## Exact contact law at a finite prime bank

The CRT makes all primitive coefficient pairs independent modulo p^E. At a split prime, ask whether the logarithmic derivative aζ^a+bζ^b, on a specified cubic root, vanishes modulo p^j for 1≤j≤E. The coefficients ζ,ζ² are units and fixed by the prescribed mod-3 residues. Primitivity forces a, and then b, to be a p-unit in this event. For every unit a, the permitted b form exactly one class modulo p^j. Dividing φ(p^E)·p^(E−j) by the primitive pair count p^(2E)(1−p^−2) gives

    Pr(specified mark and h≥j) = 1/[(p+1)p^(j−1)].

The marks are disjoint by the derivative determinant, and the norm a²−ab+b² has the same valuation as its unique vanishing derivative factor. At an inert prime nothing happens. The primary order on the chosen mark is p^min(E,(v−1)h), and the product of two torsion elements there is nonzero exactly when h<min(E,(v−1)h). Thus for E≥2,v≥3 its probability is 2(1−p^(1−E))/(p+1), versus the probability 2/(p+1) of any torsion. The two no-event products differ by a ratio tending to a positive finite constant, because the differences are O(p^−2). For torsion absence,
    
    (p−1)/(p+1) = (1−1/p)^2/(1−1/p²);

apply [Williams's Mertens theorem for arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) to the squared product in the class 1 mod 3. The same finite law was checked by exhaustive counts over 274,248 primitive pairs at the inert primes 2,5 and split primes 7,13,19 at sample exponents two or three.

## The continuous limit from the prime addresses

For compactly supported nonnegative test functions g_+,g_- on (0,1], write t_p=log p/log y. The Laplace functional of the marked points is the product of
    
    1 + [(exp(−g_+(t_p))−1)+(exp(−g_-(t_p))−1)]/(p+1)

over split p. In the logarithm, terms quadratic in 1/p vanish as the support is bounded away from zero and therefore p tends uniformly to infinity. The prime number theorem in the two reduced progressions modulo 3 and partial summation give ∑_(y^a<p≤y^b,p≡1 mod3) 1/p → (1/2)log(b/a) for 0<a<b≤1 (also by the arithmetic progression Mertens theorem). Step approximation gives the stated Poisson functional and independence.

Replacing the exponent min(E,(v−1)h) by c on every active prime changes the two total logarithmic weights, in expectation, by at most a constant times ∑_p log(p)/p², finite. The error divided by log y vanishes. For the truncated point-process weight near zero, partial summation from the usual Chebyshev bound gives ∑_(p≤y^ε) log(p)/p ≪ ε log y, so the omitted normalized contribution is O(ε) in expectation uniformly. Letting ε→0 identifies each total as the sum of the locations of its independent scale-invariant process. Its Laplace transform is

    exp[(1/2)∫₀¹ (exp(−s t)−1) dt/t],

the parameter-one-half generalized Dickman law in [Arratia, Barbour and Tavaré](https://user.math.uzh.ch/barbour/pub/Barbour/ABT_PDScaleInvt.pdf#page=4). The sum doubles the intensity. This argument does not assert an equidistribution theorem for deterministic shift sequences, nor transfer the defect distribution to an analytic absolute-shtuka chart.
