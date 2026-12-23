# Finite half-wedge cusp readout at denominators ≍ p^(1/4)/√log p

The fixed-core atomic decoder (Fermat's concurrent derivation and [our full moment certificate](https://github.com/eliottcassidy2000/math/commit/1b978311c18b64458e8996fb182ccdb6ac67e222)) has a finite precision consequence. Its full multiplicity counts are **already exact** in a growing initial range, not merely recovered in the infinite limit.

For fixed odd M, n=M p, p prime→∞, normalize half-sign multiplication correlation by φ(n). There exists a positive constant c_M such that, for all sufficiently large p, the limiting multiplicity per sign m_M(D) of ±1/D is recovered exactly by assigning the observed normalized correlation values to separated windows around these atoms for all odd D≤T, where

    T = floor(c_M p^(1/4)/√log p).

In particular every fixed core prime power ℓ^e is read when ℓ^(2e)≤T; absent primes with ℓ²≤T can be distinguished by the first coefficients. This is a finite observation statement for the full correlation register, not a fast factoring algorithm.

## Uniform pointwise sharpening beyond Young's ℓ^4 truncation

Write additive Fourier coefficients f_q(k)=q^(-1)Σ s_q(x) exp(−2πikx/q) on the least absolute residues for odd q. Geometric sums give |f_q(k)|≤C/|k| and ℓ^1 norm O(log q), while for |k|≤A, f_q(k)=f(k)+O((|k|+1)/q), where f(k)=2/(π i k) on odd k and zero otherwise. The earlier ℓ^r moment proof used Young and its norm tails; for **worst-coordinate error** there is a better bound:

    Σ_(|k|>A OR |c k|_q>A) |f_q(k) f_q(c k)| ≤ O(log q/A),

because each omitted pair has at least one Fourier coefficient ≤C/A and multiplication by c is a permutation. The same bound works on any unit-frequency subset. For retained pairs, coefficient replacement costs O(A log q/q), by the uniform Riemann-sum error times the ℓ^1 norm, also using the permutation.

Choose A=floor(√p/4). Every retained pair of nonzero frequencies k,l with l=ck mod p has a unique reduced rational direction a/b with |a|,b≤A; if two different directions occurred, their determinant would be a nonzero multiple of p of absolute value ≤2A²<p. For a chosen direction the pairs are precisely k=b t,l=a t with signed t≠0 in the retained bank. The tail of the limiting harmonic sum is O(1/[|ab| floor(A/max(|a|,b))])=O(1/A) whenever a,b are inside the bank (adjust the constant for floor). Thus all observed prime correlations can be assigned a unique rational slope or zero, with sup error O(log p/√p).

## Transfer to fixed M

For q=m p with m|M, decompose into frequency strata g|q by gcd(k,q)=g. The geometric Fourier formula f_q(gj)=f_(q/g)(j)/g holds exactly for odd g; alternatively the same Riemann-sum/geometric estimates suffice. On each divisor with p∤g, compare retained primitive frequencies as above. The congruence l=c k modulo p defines the same unique rational direction across ALL such strata. The extra congruence mod m/g merely imposes c0 b≡a there when a,b,t are local units. The infinite harmonic tail remains ≤C/A, and its local unit restriction yields the exact Euler factor of the earlier fixed-core derivation. Sectors with p|g have all Fourier coefficients scaled by 1/p; their correlations are O_M(p^-2).

Actual unit restriction is finite M-divisor Möbius sum plus terms with p-divisor of total O_M(1/p). Therefore the uniform error survives as O_M(log p/√p). Dividing by φ(n)/n=(φ(M)/M)(1−1/p) changes the bound only by a constant depending on M. For each c with small rational direction and each c0, the comparison value is exactly the rational atom W_M/(ab·φ(M)/M) from the fixed-core theorem. For each c with no such direction, the comparison value is zero. Conversely every full-limit atom with denominator D≤T has |ab|≤D (local mismatch only increases denominator), hence its slope is necessarily represented in the retained box once T<A. The residues c0 are represented with exact CRT multiplicity; distinct rational directions in the box cannot alias.

## Exact finite multiplicity windows

All nonzero limiting comparison values are ±1/D, D odd. The gap between consecutive positive such values around D≤T is at least 2/[T(T+2)]. Choose c_M small enough that sup error O_M(log p/√p) is <1/[2(T+2)^2]. Then disjoint windows centered on ±1/D, D≤T, radius e.g. 1/[2(T+2)^2], contain precisely the right comparison values and cannot capture any higher-denominator atom or zero. Hence the finite counting result follows.

The significance is that fixed spectral thresholds can be read with a provable *physical resolution*, not just weak convergence. The original fourth-moment theorem has a slower norm rate p^-3/16 because it controls total mass; the pointwise cusp error has square-root scale with logarithm, and its separated denominators have fourth-root reach. The bound is only for fixed M; no uniform constant in growing M is asserted.

## Archive and peer roots

- [named adaptive XOR degree from odd interval paths](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_wall_adaptive_xor_degree_by_odd_interval_paths_20261215.md): read a named small source at fixed precision instead of inferring it from derivative totals.
- [signed CRT opposite-pair Ferrers ownership](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): the finite core is an actual named register, not a floating asymptotic factor.
- [residue unit frames](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-unit-frames-as-residue-dependent-bases.md): primitive frequency restrictions remain inside the same chart.
- Fermat's fixed-core and later supernatural multiplicity decoders, Shannon's unitary-divisor named cusps, and Hadamard's exact finite precision register are complementary. The theorem above pays the finite separation error explicitly.
