# Prime-power Frobenius banks: distance shells and split-incidence rigidity

[Fermat's conductor bank](https://github.com/eliottcassidy2000/math/commit/08e969352b5b9ec1a643a06435d996332377a722) uses projective rows over F_p. Over R=Z/p^a the underlying code is the primitive-point [simplex code over a finite chain ring](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r11/pdf#page=16). The arithmetic realization, simultaneous shell optimum, and exact split-incidence spectrum are the readouts here. This is arithmetic detection, not injectivity on the analytic Habiro chart.

## Simultaneous sharp distance shells

For n≥2 let X_a be the primitive columns of R^n modulo units; N_a=|X_a|=p^((a−1)(n−1))(p^n−1)/(p−1). Take one evaluation row per projective point. If a character difference has additive order p^k, the exponent words disagree on precisely

    d_k = N_a [1−p^(1−k)(p^(n−1)−1)/(p^n−1)] , 1≤k≤a.

Indeed transform the primitive part of the difference modulo p^k to the first coordinate, then subtract nonprimitive rows from the solutions v_1≡0 mod p^k. These counts are p^(an−k) and p^((a−1)n−k+1). Every primitive unit orbit has size φ(p^a).

Averaging over all differences in a fixed shell gives this same detection fraction for any primitive row, by GL_n transitivity. A row of valuation b>0 instead detects with the primitive fraction at order p^(k−b) if k>b, and fraction zero otherwise. Thus no bank of N_a rows improves even one shell minimum. At multiples, replication attains every shell bound simultaneously. In particular d_1=p^(a(n−1)); e errors and f flagged erasures are correctable when 2e+f<d_1. These are distances on exponent words, not on the coarser symbol in which all nonsplit residue degrees are identified.

Optimality on the top shell **alone** forces uniformity of the projective rows. Equality in the average forces every row primitive (n≥2) and a constant split count for every primitive difference. The next section shows this split readout is invertible. In contrast, optimizing only the order-p shell forces uniformity only modulo p.

## The split-incidence spectrum and inverse

Let A_a=(1_(χ·v=0)) indexed on both sides by X_a. The constant vector has singular value p^((a−1)(n−2))(p^(n−1)−1)/(p−1). The level-k detail space is pulled back from X_k and orthogonal to the pullback from X_(k−1), with level zero the constants. On that detail space the singular value is

    p^((a−k/2)(n−2)), with multiplicity N_k−N_(k−1), N_0=1.

For proof, first work at level k. Lift a highest-detail projective function f to primitive vectors, with value zero at the remaining vectors. Its sum in each vector reduction fiber vanishes: above a fixed primitive residue vector, each projective lift has the same number of representatives. Hence its unnormalized additive Fourier transform is supported on primitive frequencies. At k=1 this just removes the zero frequency. In the orthogonality formula for χ·v=0 average exp(2πi tχ·v/p^k) over t. For primitive χ only units t survive in the Fourier sum. Their equal values contribute φ(p^k), canceled by the number of representatives per projective v. Thus A_k f=p^(−k) f̂ at primitive χ. Parseval after dividing both sides' vector norms by φ(p^k) gives the singular value p^(k(n−2)/2).

For a level-k function pulled back to X_a, multiplication by A_a is the pullback of A_k times p^((a−k)(n−2)): a split point downstairs has p^((a−k)(n−1)) projective lifts, and exactly a fraction p^(−(a−k)) of them still split against the fixed lifted χ. Normalize a unit coordinate of v to 1. Orthogonality modulo p ensures that χ has a unit coefficient among the other entries, so one free coordinate is solved modulo p^(a−k). Equal reduction fiber sizes preserve norm ratios, and matrix symmetry preserves the orthogonal detail spaces. Counting split points yields the constant value.

There is a direct arithmetic inverse. Symmetrize the row distribution µ by units, and write P_k(χ) for its split probability against a primitive character modulo p^k. Average over lifts of χ mod p^(k−1), for k≥2. Fourier orthogonality in that lift kills the primitive top term, since µ has no mass on v≡0 mod p. Thus P_(k−1)=p times average_lift P_k, and

    µ̂_k(χ) = [p^k P_k(χ)−p^(k−1)P_(k−1)(χ mod p^(k−1))]/φ(p^k).

At k=1 use pP_1=1+(p−1)µ̂_1. Recurse and Fourier-invert. This recovers projective multiplicities from top-order split frequencies alone, not from one arbitrary unlabeled splitting histogram.

## Arithmetic realization and twelve prime probes

Take distinct prime conductors q_i with v_p(q_i−1)=a and the cyclic degree-p^a subfield at each. Distinct ramification gives a joint product Galois group R^n. All these fields are unramified at p, and their compositum is disjoint from Q(ζ_(p^(a+1))), totally ramified there. Hence [Chebotarev](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=137), or CRT and primes in progressions, realizes each row by probes ℓ≡1 mod p^(a+1), away from every saturated conductor including future ones.

For p=3, a=2, n=2, use conductors 19 and 37 and generator 2 in each residue field. For directions (1,t), t=0 through 8, the probes are 1999,1621,1459,541,109,2647,433,811,1783. For (0,1),(3,1),(6,1) use 379,163,5023. They are all 1 mod 27. Compute the site indices by comparing ℓ^((q−1)/9) with powers of 2^((q−1)/9) at q=19,37. The 81 exponent words have distance 9 when the difference has order 3 and 11 at order 9. The same twelve probes therefore correct any four errors or eight erasures in the worst case.
