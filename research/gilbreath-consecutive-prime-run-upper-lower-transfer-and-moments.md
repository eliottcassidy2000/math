# Prime-run bounds in both directions: periodic upper tails and all-depth lower witnesses

These are statements about **actual consecutive primes**, rather than realizations on an admissible wheel. They concern two different families: periodic half-gap templates versus unrestricted divisibility in a difference array. In particular an upper bound for the former cannot be silently turned into one for the latter.

## 1. Every fixed-period prime rail has an exponential upper tail in its length

Write half-gaps \(g_i=(p_{i+1}-p_i)/2\), and fix a period b≥1. A qualifying actual run of N consecutive primes contained in [X,2X] has half-gaps periodic of period b on that window (period need not be minimal). Put \(m=\lfloor N/b\rfloor\), and let S be twice the sum of the first b half-gaps, i.e. the ordinary distance from its first prime to prime number b+1 in the window. Restrict to N≥2b so that S is defined. Every odd prime ℓ≤m with ℓ<X divides S: otherwise the first lane of this periodic window, which has at least m vertices and step S, covers all residues mod ℓ. This contradicts primality because the primes in the run exceed ℓ. Thus

    S ≥ P_odd(min(m, ceil(X)−1)),

where P_odd(t) is the odd primorial through t. In the actual application m<X for large X, since there are fewer than X primes in [X,2X]. When m tends to infinity this forces log S≥(1+o(1))m. Neither the phase nor the amplitudes of the b-periodic gap list were fixed in advance.

Let R_b(X,N) be the number of possible starting indices. Each b-gap span can be charged to its constituent gaps, and each individual gap is counted at most b times across all b-gap spans. Hence the exact tail inequality is

    R_b(X,N) ≤ bX/P_odd(m).

In particular, for fixed b and any δ>0, the fraction of primes in [X,2X] beginning such a contained run of length at least (b+δ) log log X is at most (log X)^(−δ/b+o(1)), unconditionally. This controls the frequency of true consecutive-prime runs even without assuming a uniform Cramér cap.

More generally, if Δ_i denotes the ordinary prime gap, and M_j(X) sums Δ_i^j over gaps entirely in [X,2X], then for every real j≥1,

    R_b(X,N) · P_odd(m)^j ≤ b^j M_j(X).

This follows from convexity applied inside each b-term span and the same bounded-overlap charging. Thus a new prime-gap moment estimate can be imported directly as a stronger run-density bound; conversely, frequent long periodic blocks would force a large gap moment. Under the [RH-conditional square-gap estimate recorded by Heath-Brown](https://matwbn.icm.edu.pl/ksiazki/aa/aa41/aa4118.pdf), \(M_2(X)\ll X(\log X)^3\), the j=2 fraction is \(\ll_b (\log X)^4/P_{\rm odd}(m)^2\). Take the better of this and the unconditional first-moment bound.

For worst-case runs, any uniform ordinary gap cap G(X) in [X,2X] gives \(P_{\rm odd}(m)\le bG(X)\). The [Baker–Harman–Pintz theorem](https://doi.org/10.1112/plms/83.3.532) yields N≤(0.525b+o(1)) log X, generalizing the two-phase b=2 cap. Cramér-scale G(X)=O(log²X), if proved, gives N≤(2b+o(1)) log log X. The named four-phase rail is special: its [sharper forced primorial through roughly N/3](https://github.com/eliottcassidy2000/math/blob/914f2b424cae6fa24c772771824618a679322/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md) improves the 4 in these logarithmic-to-primorial comparisons to 3. These are one-way deductions; a periodic-run bound by itself need not control individual gaps.

## 2. Any finite collection of moduli has simultaneous log-log runs at every accessible depth

Fix an integer Q≥2 and ε>0, and write φ(x)=log log x. Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://doi.org/10.1112/S0010437X16007296), with **fixed** modulus 2Q and class 1. For a sufficiently small constant c_ε>0, take m=floor(c_ε φ(X)). There exist X^(1−o(1)) distinct prime starts p_i≤X with

    p_i ≡ p_(i+1) ≡ ... ≡ p_(i+m) ≡ 1 mod 2Q,
    p_(i+m)−p_i ≤ ε log X.

To get the stated count, choose c_ε also less than 1/(2C) for the C in the theorem: its denominator is exp(O_Q((log X)^(Cc_ε)))=X^o(1). The starts below X^α, for any fixed α<1, may be discarded without changing the exponent. No uniformity in a growing Q is needed.

In the half-gap difference triangle of this **actual** window every entry is divisible by Q, at every depth d with 0≤d<m. The base half-gaps are divisible by Q because successive primes agree modulo 2Q; the absolute difference operator preserves Q-divisibility. Depth d has exactly m−d such consecutive entries, each bounded by ε log X/2 since the largest half-gap is at most that quantity and differences of nonnegative entries cannot increase the maximum. Taking Q divisible by 2 and by any specified finite bank of odd primes forces simultaneous even parity and all those odd divisors, on the same windows. In particular with d≤m/2 the run length is ≫_ε log log X, even in a logarithmic-height cap. This rules out **o(log log X)** as a uniform bound for unrestricted zero-divisibility runs at fixed such moduli (even at depth one). It does not reach the leading Gilbreath wall coming from prime 2, nor give matching upper bounds or force prescribed nonzero residues.

For odd q and depth zero, the equivalence is exact: q divides every half-gap of a window iff all its primes agree modulo q. At positive depth only the forward implication is used. Consequently a general small-modulus upper theorem must tolerate Maynard's same-residue runs, whereas the special periodic upper-tail calculation uses a different marked invariant, one shared period stride. A proof for one branch cannot substitute the invariant of the other.

Archive ingredients: the [large-modulus actual-prime charging argument](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-large-modulus-run-no-height-cap.md) suggests charging the common span once; [named-rail guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) distinguish a mark on one rail from a common mark on the whole window; and the [odd modular margin](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-coarse-sweeps-and-odd-modular-margin.md) cautions that fixed-small-modulus runs are outside large-modulus transfer estimates.
