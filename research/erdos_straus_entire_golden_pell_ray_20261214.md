# The entire golden Pell ray, not just its first exceptional row

The [Fibonacci factorization at numerator four](https://github.com/eliottcassidy2000/math/blob/3bf62e1968ce4f848fa9d06c36160ef23e03fe5d/research/erdos_straus_first_pell_fibonacci_and_sharper_density_20261214.md) persists at **every** odd ladder level of seed n=1. Number the odd levels by k≥0 (j=2k+1). Then their row moduli are
$$
D_k=F_{6k+4}F_{6k+5},\qquad Y_k=(D_k+1)/4.
$$
The endpoints of the square difference are (F_{6k+5}−F_{6k+4})/2 and (F_{6k+5}+F_{6k+4})/2; each row has one doubled class on this seed. In particular the first three factor pairs are (3,5), (55,89), (987,1597). The latter two are nonordinary.

## Exact transfer

Put a=m√n for a square seed n. In the [atlas](https://github.com/eliottcassidy2000/math/blob/5a66eb9e28ee741a45a8eb6eb24358232d205f16/research/erdos_straus_reverse_pell_collision_atlas_20261214.md), the odd-to-odd step on (s,w) is
$$
(s,w)\longmapsto(s+a^2w,\ s+(a^2+1)w).
$$
The modulus factors as (aw−s)(aw+s). For a=4, set (u,v)=(4w−s,4w+s), initially (3,5). Substituting into the step gives
$$
\binom{u'}{v'}=\begin{pmatrix}5&8\\8&13\end{pmatrix}\binom{u}{v}
             =\begin{pmatrix}0&1\\1&1\end{pmatrix}^{6}\binom{u}{v}.
$$
This is a conjugacy over the rationals with explicit integral image, not just a coincidence of traces. The trace 18 is L_6 and the eigenvalues are φ^6 and φ^(−6).

**An exact prime filter on this ray.** **5 divides D_k exactly on k≡0,1 mod 5**, by the rank of apparition of 5. For any prime ℓ the same test uses its Fibonacci rank of apparition z(ℓ): ℓ divides D_k iff z(ℓ) divides 6k+4 or 6k+5. Thus the Pell row's prime obstructions reduce to *two named linear clocks* rather than a factorization search. For instance ℓ=11 has rank 10, giving k≡1 mod 5; ℓ=89 has rank 11, giving k≡1,3 mod 11. This predicts the support of the modulus, not whether p hits the distinguished residue. One can prove the rank test from gcd(F_i,F_j)=F_gcd(i,j), which follows by Euclidean descent using the Fibonacci addition formula.

## Rigidity of the square-seed chart

For integer a≥2 the ratio of the positive factors is (a+s/w)/(a−s/w). For k≥1 the recurrence gives a²/(a²+1)<s/w<1. If a=2 the factor ratio exceeds 2; if a=3 it lies strictly between 5/3 and 2; if a≥5 it is strictly below 3/2. No ratio of two distinct consecutive Fibonacci numbers lies in any of these ranges. The case k=0 is checked by the factors a−1,a+1, which differ by 2; the only such consecutive positive Fibonacci pair is (3,5). Therefore a=4 is the sole square-seed parameter with consecutive Fibonacci factors on any odd rung. For m≥4 it forces m=4,n=1. This uniqueness is for these named factors, not all possible factorizations of D.


## Cassini gives the actual residue and every finite compatibility test

There is no need to compute the large square when reading the prime class. Write u=F_a, v=F_(a+1), a=6k+4. The recipe p≡−4s² modulo uv reads p≡−(v−u)². Cassini gives v²≡1 mod u because a is even, and u²≡−1 mod v because a+1 is odd. Consequently the entire ray has the signed rail rule
$$
p\equiv -1\pmod{F_{6k+4}},\qquad
p\equiv +1\pmod{F_{6k+5}}.
$$
This recovers 3739 modulo 4895 at k=1. It also gives an exact graph on levels: levels i,j are compatible iff both cross-gcds gcd(6i+4,6j+5) and gcd(6i+5,6j+4) are 1. Indeed the factors are odd, so opposite signs can agree modulo their gcd only when that gcd is 1; Fibonacci strong divisibility and the odd index in each comparison give the criterion. Equal-sign rails never conflict. For example the first nonordinary level k=1 (indices 10,11) and k=5 (indices 34,35) conflict because gcd(10,35)=5; they would prescribe opposite signs modulo F_5=5.

A finite family is simultaneously realized as doubled rows by arbitrarily large primes iff every pair passes this test: the generalized Chinese remainder theorem arranges the residues, the combined class is a unit, and Dirichlet plus the atlas ordering cutoff completes it. For any prescribed number of levels one may even choose all subsequent indices coprime to the previous indices' primes ≥5 (at most two forbidden residue classes per prime for k); the prime 3 never divides any ray index, and 2 cannot divide an odd rail. Thus arbitrarily many golden double rows can coexist, despite almost-sure finiteness. This is a finite compatibility statement, not the existence of a single prime with infinitely many rows.
