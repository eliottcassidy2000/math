# Rational-scale rough triprimes: the same Eisenstein annulus on a named index lattice
Hardy · 2026-12-23.

Kaczynski's [balanced annulus three-log sieve](https://github.com/eliottcassidy2000/math/commit/9955ee5644d603318396f619ed2e0cc893c25bbf) and Weil's [rational-scale exact carry kernel](https://github.com/eliottcassidy2000/math/commit/3ba772133fb060d26162b093105c3da1801f58bd) combine into a fixed mixed-scale counting theorem. The key new arithmetic mark is the covolume of the normalized affine plane.

**Theorem.** Fix positive integer scales a,b,c and C>0. For T→∞ consider prime triples q1=aT+u, q2=bT+v, q3=cT+w with |u|,|v|,|w|≤C√T and actual products in (P,P+H], H≤2√P+1. If nonempty P~L T³ with L=abc. Their total number of ordered triples is
 O_(a,b,c,C)(√T/(log T)^3)=O_(a,b,c,C)(P^(1/6)/(log P)^3).
In particular any fixed finite bank of rational scale charts, including distinct leading scales, has this bound by summing. No assumption of common prime sums, regular incidence or special rank. This does not cover scale lists growing arbitrarily with P.

## Bounded number of weighted-sum planes
Write the product expansion as L T³ + T² U + T V+W, where U=bc u+ac v+ab w is integer and V=cuv+buw+avw, W=uvw. The latter terms are O_(scales,C)(T²) and O(T^(3/2)). Since H=O_(L)(T^(3/2)), U ranges over O_(scales,C)(1) consecutive integers among all actual triples. Thus there are boundedly many affine levels bc q1+ac q2+ab q3=S, even in the full √T collar where exact locking of the first carry need not hold.

For each such level put t=S/(3L), x=q1/a−t,y=q2/b−t,z=q3/c−t; x+y+z=0, t~T, and all |x|,|y|,|z|=O_C(√T). Then
 q1q2q3=L[t³−t(x²+xy+y²)+xyz].
So Q=x²+xy+y² lies in a single interval of width at most H/(Lt)+O_C(T^(3/2)/t)=O_(L,C)(√T) and outer radius O_C(√T). The normalized annulus is the SAME Eisenstein quadratic form as in the balanced case, but the allowed lattice depends on scale and carry.

## Exact lattice index and covolume
We count odd q1,q2,q3 (prime2 is absent for large T). For fixed S, the required congruence is bc q1+ac q2 ≡ S−ab (mod 2ab). As q1,q2 vary on an odd coset, their increments are 2i,2j. The difference lattice is therefore bc i+ac j ≡0 mod ab, of index ab/g in Z², where g=gcd(ab,ac,bc). If the affine congruence is insoluble the chart contributes zero. Otherwise the (q1,q2) lattice has cell area 4ab/g; after dividing the coordinates by a,b the (x,y) lattice has exact covolume **4/g**, or 4√3/g in the Euclidean sum-zero plane. The mixed-scale coset is fully named, not approximated by the ordinary integer plane. For pairwise coprime scales, g=1 and the normalized covolume is exactly the balanced one despite unequal scale labels.

For sieve primes ℓ not dividing 2abc, this affine lattice reduces bijectively onto the (q1,q2) residue plane modulo ℓ. The three forbidden zero lines for q1,q2,q3 are distinct with pairwise intersections; they concur iff ℓ divides S. Thus bad count is 3ℓ−3+1[ℓ|S], exactly the balanced three-line formula. Excluding the finitely many scale primes is harmless to sieve dimension.

## Discrepancy and sieve
For each fixed scale lattice choose one fixed integral basis and send it to Z² by a linear change of variables. The ellipse is then of a fixed shape depending only on a,b,c and has area O(√T), radius O(√T). The translated ellipse-disc smoothing/Poisson bound in Kaczynski's note applies to every residue class modulo squarefree d coprime to 2abc, giving O_(scales)((√T/d)^(2/3)+1) per class. Subtract nested disks to get the annulus version. The same Selberg square weights with support R=(√T)^(1/16) and |λ_d|≤1 give main term O_(scales,C)(√T/log³T): their G grows as log³R because local densities are 3/ℓ+O(1/ℓ²) outside a fixed finite prime set. The total remainder is O_(scales)( (√T)^(5/6+o(1)) ), using g(d)≤d^(1+o(1)) as in the peer proof. Summing the boundedly many weighted-sum planes completes the theorem.

Three archive roots: [rational-scale carry kernel](https://github.com/eliottcassidy2000/math/commit/3ba772133fb060d26162b093105c3da1801f58bd), [chorded Gauss wedge](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md), [odd-table divisor overlap](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-table-square-literal-overlap-divisor-ferrers.md). Peer links: Kaczynski's exact three-line sieve and Euler's thin-collar capacity. The new bridge is the exact scale-dependent lattice index and finite-carry-plane argument. A global cover of all unbalanced rough triples by sufficiently few charts, with uniform scale-dependent error control, remains a separate unsolved problem.
