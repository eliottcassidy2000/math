# The golden ramification block, Petersen charts, and an integral pentagon

December 9, 2026. Builds on the [golden quintic](golden_quintic_recursive_colors_20261203/QUINTIC.md), [Neményi normal form](five_stress_connection_atlas_20261112/STRESS.md), [five-site deletion cards](nemenyi_five_eleven_deletion_20261208/README.md), [signed period-three projective return](base11_fifth_golden_projective_105_20261208/README.md), and [integral Kummer clocks](absolute_kummer_overlap_integral_clocks_20261209.md). All valuations below have v(5)=1. The final section is a model-design consequence, not an absolute shtuka.

## 1. Keep the operator, not the eigenvalue algebra with a Frobenius lift

Over R=Z_5, the Fibonacci matrix Q=[[1,1],[1,0]] has determinant −1. Write N=2Q−I, so N²=5I. With the cyclic vector e_1, the columns e_1,N e_1 have determinant 2, a unit. The marked module is the regular lattice of O=R[π]/(π²−5), with π acting by N. The coefficient-of-π pairing (x,y)↦[π](xy) has matrix [[0,1],[1,0]] in (1,π); it is perfect integrally even though raw trace has Gram matrix diag(2,10).

Evaluation on the two eigenlines after extending scalars to O has matrix [[1,π],[1,−π]]. Its Smith factors are 1,π, and its image in O² is exactly the pairs congruent modulo π. In particular the matrix preserves an entire nilpotent direction that the two coincident scalar reductions do not see.

There is no commutative 5-torsion-free R-algebra B with 5 not invertible containing a root φ of X²−X−1 and carrying a ring endomorphism lifting absolute Frobenius of B/5B. Indeed π=2φ−1 has π²=5, so Φ(π)≡π⁵=0 mod 5B. But Φ(π)²=5, which would make 5 invertible by cancellation. This is not a claim that the golden unit ceases to be a unit: it remains a unit in O. It is a no-go for putting it in the indicated Frobenius-lift algebra. A free rank-two module over R with Q as a linear transport is a different datum; the coefficient Frobenius lift on R is the identity. It does not have to restrict to a Frobenius lift on the ramified internal endomorphism algebra.

Projective Q has order 5^r modulo 5^r for all r≥1. It is scalar iff F_n≡0 there, since Q^n=F_n Q+F_(n−1)I. The ratio of its two eigenvalues differs from 1 by valuation 1/2, and raising such a unit to the fifth increases this valuation by exactly 1 (the linear binomial term dominates). For n prime to 5 raising preserves the starting valuation. Binet division by π gives v(F_n)=v(n). Thus even after eigenvalues merge mod 5, the projective matrix shifts a five-cycle, and that rotation has a genuine tower of lifts.

## 2. Fold the tensor pair: precisely the Petersen collision lattice

Take the rank-four algebra R[π_1,π_2]/(π_1²−5,π_2²−5) and keep the simultaneous-sign invariants. Since 2 is a unit, they are exactly R[Z]/(Z²−25), Z=π_1π_2. Put H=(5+Z)/2, so H²=5H. In basis (1,H) multiplication by H has columns (0,1) and (0,5). Its two branch evaluations have common reduction modulo 5: its evaluation lattice is the pairs in R² congruent mod 5, not the full product. The raw branch defect is one length-one Z_5 quotient, and the coefficient-of-H pairing is again perfect (Gram [[0,1],[1,5]]).

Now let P be the Petersen graph in its Kneser description: the ten two-subsets of five marks, adjacent if disjoint. Let B be the ten-by-five incidence matrix of pairs versus marks, A the adjacency matrix and J the five-by-five all-ones matrix. Direct counting yields

    B^t B = 3I+J,     AB = B(-2I+J).

The first matrix has determinant 8·3⁴, a 5-adic unit. Thus the edge-label lattice decomposes as im B direct-sum ker B^t over R. A acts by I on ker B^t: the sum of the coordinates there vanishes, and A=J_10+I−BB^t. On im B we only have to understand J. The plane spanned by e_1 and the all-ones vector has matrix [[0,0],[1,5]] for J, exactly the folded golden block. It splits integrally from a rank-three submodule killed by J: in the sum-zero hyperplane the vector ones−5e_1 is primitive and extends to a basis. Hence on the plane, A+2I is multiplication by H. The other channels are I (rank five) and −2I (rank three). The eigenvalue collision 3≡−2 is genuine: A+2I on the marked plane mod 5 has nonzero rank one and square zero. Keeping only its two scalar eigenvalues erases it.

The plane uses a distinguished mark. The five possible planes share the same all-ones line; the incidence presentation B is the mark-equivariant object. This is why a local two-dimensional compression should travel with a mark or with transition data.

## 3. The true five-sheet golden packet and its exact integral price

Let u=(φ²)^(1/5), ζ a primitive fifth root, and θ_j=ζ^j u+ζ^(−j)u^(−1). In the degree-20 splitting field M (see the prior quintic note), u reduces to −1. Since v(φ²+1)=1/2, the equation u⁵+1=φ²+1 forces v(u+1)=1/10: if v(u+1)≥1/4 the left has valuation at least 5/4, and below 1/4 the fifth power is the unique term of smallest valuation. Therefore v(u−u^(−1))=1/10. For distinct i,j,

    θ_i−θ_j = (ζ^i−ζ^j)(u−ζ^(−i−j)u^(−1)),

and the second bracket differs from u−u^(−1) by an element of valuation at least 1/4. Thus all ten differences have exactly d=7/20. This denominator forces total ramification of M at 5. Moreover, after division by s=(ζ−1)(u−u^(−1)), the five differences θ_j−θ_0 reduce to j in F_5: expand ζ^±j to first order, the error having valuation ≥1/2. The underlying reduced space has one point; its first normalized scale has five distinct marks.

The full evaluation of polynomials of degrees 0 through 4 on those marks has Smith valuations (0,d,2d,3d,4d) over the local integers of M: center at θ_0, extract s^k from column k, and the residual Vandermonde is invertible. The determinant valuation is 10d=7/2, matching the quintic discriminant. Also θ−3 is Eisenstein; the same Frobenius-lift obstruction holds directly even without adjoining φ: mod 5 its fifth power is zero, so its putative Frobenius image lies in 5B. In the Eisenstein equation at that image, all nonconstant terms then lie in 25B, but the constant is 120. In a 5-torsion-free algebra with 5 noninvertible this is impossible.

## 4. Three deviator and two pressure sensors: the Petersen chart atlas

In the fixed isothermal net h=z, sample z=x+i and put B=b+ic in the prior real normal form, using a for the coefficient of |z|². Read amplitude L and pressure P. Absorbing a constant in pressure:

    L(x)=C'+2b x+a x²,
    P(x)=p0−b x²−(2/3)a(x³−3x)−2cx.

This is locally a five-real-parameter Neményi field; the 5-adic extension here is of the polynomial sensor model, not of physical elasticity. For a two-subset T of the five sample sites, use pressure at T (r,s), and amplitude at the complement (u,v,w). In parameters (C',2b,a,c,p0) the determinant is

    2(s−r)(v−u)(w−u)(w−v).

In particular the chart naming set is precisely the ten vertices of Petersen. Two adjacent charts have fully disjoint pressure pairs, so four sites switch which measurement they contribute and one amplitude site survives. For the golden marks every raw chart pays the same determinant valuation, 4d=7/5. More precisely each raw chart has Smith valuations (0,0,d,d,2d): Newton-expand the amplitude around u, producing factors 1,(v−u),(w−u)(w−v). For the pressure subtract P(r) and divide by s−r; use the remaining two source coordinates P(r), (P(s)−P(r))/(s−r). Their map from (c,p0) has unit determinant, and all coefficients are integral. Hence the normalized chart has unit determinant. This is a genuine compression relative to the full quintic evaluation: two pressure measurements replace the two deepest Vandermonde levels, but preserve all five parameters in this *constrained* two-channel model.

Use the five chart labels T_i={i,i+1} mod 5 and order them by i=0,2,4,1,3 along the Petersen outer pentagon. With the normalized chart maps C_i over the local integers, transport is C_j C_i^(-1). The three-edge and two-edge routes around the pentagon agree integrally. This is a pentagon *test* modeled on Mac Lane coherence, not an identification of the two types of pentagon; the equalities here follow from a common parameter module and do not force arbitrary candidate overlap maps to descend. The other five Petersen sites give a second cycle and connect via disjointness. Gauge-independence comes from using actual differences in the divided differences, not an arbitrarily chosen ramification uniformizer. Inertia permutes the labeled charts and acts on their coefficients, hence commutes with this transport in the semilinear sense.

## 5. A dynamical check: the signed triple does not act on every five-chart set

The old signed cycle (−7,5,−1) is cycled by U=[[1,−13],[1,3]] as a Möbius transformation. U/4 has determinant one and trace one, so its fifth power is its inverse, though its Dickson trace is unchanged. It reverses a real dynamical cycle without changing the trace. Modulo 5, U has two three-cycles on P¹(F_5), while Q has one fixed line and one five-cycle. Both determinants are squares mod 5. Their two permutations generate all 60 elements of PSL_2(F_5) on six sites (exact replay), so U does not preserve the marked five-site complement of Q's fixed line. Five-site charts can nevertheless transport under both: attach the excluded line and send the hole along with its five-point complement. This statement is about the finite projective model, not an identification of its entire transport group with the quintic Galois group. The normalized quintic coordinates above give an independent affine F_5 label space; matching it to a five-cycle fixes a chart, not a canonical six-point extension over the integers.

## Relevance to the absolute shtuka problem

In [Scholze's Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), the norm flow has genuine Frobenius periodicity on characteristic-p fibers without demanding an endomorphism of each ramified characteristic-zero scalar algebra. The present local design test separates (i) unramified coefficient transport, (ii) ramified operators on integral modules with marks and divided differences, and (iii) the actual geometric characteristic-p Frobenius comparison. A model discarding (ii) fails on a specific Petersen block even if all scalar spectra agree. An elementary extra flexibility is perfect integral coefficient duality instead of raw trace. Neither observation builds (iii), a global height, or a six-functor shtuka. The next non-tautological test is to derive the normalized edge transitions independently from *two* local arithmetic models (as opposed to comparing two bases of the same explicit module), and ask whether their semilinear comparisons and dualities agree before inverting 5.
