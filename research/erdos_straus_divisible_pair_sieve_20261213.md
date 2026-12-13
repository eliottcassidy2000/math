# The divisible-pair Erdős–Straus slice covers almost all primes

On the primitive-port graph, enforce Type II and u=1, but let its ray height t grow. Then one p-multiple denominator divides the other. There is an absolute c>0 such that this slice misses at most O(X exp(-c sqrt(log X))) primes p≤X. This is an unconditional statement about this particular slice; it does not prove a universal Erdős–Straus theorem. In contrast, the [fixed-t=1 result](erdos_straus_fixed_height_atlas_20261213.md) freezes the other coordinate.

## A one-factor certificate

Fix h≥1. Suppose hp+1 has a prime factor q=-1 mod 4h. Define t=(q+1)/(4h) and v=(hp+1)/q. They are positive integers. Reducing qv=hp+1 modulo h gives v=-1 mod h, so w=(v+1)/h is another positive integer. Rearrangement gives p+w=4tv. The denominators (tv,pht,phtv) are the primitive Type II u=1 chart. This construction also works with composite q in the same class, but primes suffice for the bound.

## Sieve proof

Let U=floor(exp(η sqrt(log X))) for a small constant η>0, and y=U^4. For each sieve prime q>y, forbid 0, and forbid -h^(-1) modulo q for every h≤U with q=-1 mod 4h. The forbidden residues are distinct because 1≤h≤U<q. A prime p>z missed by the slice avoids all forbidden residues for y<q≤z. If ν(q) is the number forbidden, then ν(q)≤1+τ(q+1) (each eligible h divides q+1). Set g(q)=ν(q)/q and κ=1+Σ_{h≤U}1/φ(4h)≍log U. For this elementary size estimate, 1/φ(4h) is between 1/(4h) and 1/φ(h); use h/φ(h)=Σ_{d|h}μ²(d)/φ(d) and the convergent Euler product for Σμ²(d)/(dφ(d)).

We use [Bombieri–Vinogradov in its standard averaged form](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7B#sec1). For x≥y, 4U lies within x^(1/2)/(log x)^B for every fixed B when X is sufficiently large. The selected moduli 4h are distinct. Thus the total selected-prime contribution has the expected density κ with error O_A(x/(log x)^A) in the theta-weighted sum. Explicitly, include the unrestricted prime sum once and apply the theorem to each class -1 mod 4h, then sum the absolute errors. Partial summation gives
    
    Σ_{y<q≤z} g(q) log q = κ(log z-log y)+O(1),
    Σ_{y<q≤z} g(q) = κ(log log z-log log y)+O(1).

Either standard π- or theta-form suffices by partial summation; the square-root range remains available at every integration point x≥y. In the π-form one can use π(x) in the main term first and then the ordinary PNT for the resulting factor κ.

Apply [Selberg's upper bound sieve, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) to these residue sets with R=X^(1/10), z=R^(1/(4κ)). For η small enough, log z≥2 log y for all large X, since log z is bounded below by a constant times sqrt(log X)/η. For each squarefree d composed of the sieve primes, CRT gives the simultaneous count Xg(d)+O(ν(d)). The remainder in the sieve bound is

    Σ_{d≤R²} τ₃(d)ν(d) ≤ Σ_{d≤R²} d^(1/4) = O(X^(1/4)),

because 3ν(q)≤q^(1/4) throughout the growing range, by the elementary divisor bound. Normalize the Euler product defining the Selberg denominator and independently include q with probability g(q). The expected log of the resulting squarefree product is at most κ log z+O(1)=(log R)/4+O(1). Markov hence shows that at least half the Euler weight has d≤R. Since Σ g(q)²=O(1) by the same divisor bound, the sieve main term is at most a constant times

    X exp(-κ(log log z-log log y)).

The logarithmic difference is at least log 2; κ≫log U≫sqrt(log X). Primes p≤z are negligible, which proves the claimed bound.

This shows why changing h, rather than widening the primitive pair, is a proof-relevant alternate coordinate: it keeps the repeated denominator divisibility exactly, while the sifting congruences on q are independent of the chosen input prime. A conjecture that every prime has a Type II u=1 witness is false (193 already fails); the Type I companion is needed for such an all-primes question.
