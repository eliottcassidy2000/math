# Sharp rare-release escape law for symmetric real polynomials

Ordered session 27/223, crypto-notes 000209 (README at a9d52cd52f439085d5bcb306a8c318cd258878e9), inspired by the separation of real zero locations and modular parity. Standalone symmetric interpolation geometry only.

Let f(x)=p(|x|) on {0,1}^n, p a nonzero real polynomial of degree at most d. Choose x uniformly, independently mark each coordinate with probability eta, and ask whether x is a zero of f but its marked face contains a nonzero value. Let E(n,d,eta) be the maximum of that probability over p. For d>=1 fixed,

sup_{n>=1} E(n,d,eta) = (C+o(1)) d sqrt(eta), eta -> 0,
C=sqrt(2/pi) (1-exp(-c_*))/sqrt(c_*) = 0.5091881335...,
where c_*>0 is the unique positive solution exp(c)=1+2c (c_*=1.2564312086...).

The same relative asymptotic holds for growing d=d(eta)>=1 with d sqrt(eta)->0. This is a sharp square-root law in the symmetric model, not a claim for general real polynomials.

**Upper bound.** The integer root set R has at most d entries. Each weight has probability at most B_n=2^(-n) binom(n,floor(n/2)). Escape requires at least one mark. Thus E<=d B_n [1−(1−eta)^n]. For any sequence of optimizing n, n eta->0 gives the normalized bound O(sqrt(n eta))->0 using B_n=O(n^(-1/2)) and 1−(1−eta)^n<=n eta. If n eta->infinity the bound also tends to zero. On a subsequence with n eta->c in (0,infinity), Stirling gives exactly the limiting upper expression sqrt(2/pi)(1−exp(−c))/sqrt(c). Its unique maximum follows by differentiating; exp(c)−1−2c decreases then increases on the positive axis and has exactly one nonzero root.

**Lower bound.** Take n nearest c_*/eta and d distinct weights spaced two apart around n/2, all within O(d) of center. Use p(w)=product_{r in R}(w−r). Every root then escapes iff any coordinate is marked, because flipping any one bit changes weight by one to a nonroot. For d=o(sqrt(n)), the binomial mass of each root is (1+o(1))B_n uniformly (successive binomial ratios or local Stirling). This realizes the upper constant and proves the growing-d assertion.

The single-root case already prohibits any uniform bound o(sqrt(eta)) for symmetric degree one. The pointwise phase condition (spacing) is what turns the mark event into an exact witness. For a centered modular affine function the root set of weights may have many locations without paying degree, so the argument explicitly needs characteristic zero.

## Exact finite optimization

A root set splits into maximal consecutive runs [a,b] in [0,n]. At weight k in this run, the reachable weights form [k−U,k+V], U~Bin(k,eta), V~Bin(n−k,eta), independent. A polynomial root set is otherwise arbitrary subject to its size. The contribution of a run is

W(a,b)=sum_{k=a}^b 2^(-n) binom(n,k) [1−Pr(U<=k−a)Pr(V<=b−k)].

Thus the complete finite optimum is the weighted interval dynamic program. Let D(k,j) maximize the sum of W over exactly j roots in [0,k], with their runs separated by at least one absent integer. D(k,0)=0, D(k,j) impossible for j>k+1 or k<0<j. Then

D(k,j)=max(D(k−1,j), max_{a=max(0,k−j+1)..k} [D(a−2,j−(k−a+1))+W(a,k)]).

The degree-at-most optimum is max_{0<=j<=min(d,n+1)} D(n,j); adding roots is not automatically monotonic. The W in this recurrence always uses the original n. It accounts for boundary roots 0 and n without any fictitious outside bit. All coefficients can be evaluated as integers by multiplying by 2^n b^n for eta=a/b.

Exact replay: n=1..11, eta=1/3 and 1/10, all 16,354 nonempty root sets, 154 DP cardinality comparisons. At n=11, exactly three roots achieve escape probabilities 0.5374177292 and 0.3206461228 respectively. The large-d regimes beyond d sqrt(eta)->0 are not covered by the sharp asymptotic.

## Three historical connections
- [March signed Hamilton-path forward-edge inventory](https://github.com/eliottcassidy2000/math/commit/07dd38a3eff8548ac8bb0f41b0d1ee92232448e3) preserves histogram symmetry at odd order; this proof instead needs the actual root runs, not only total histogram mass.
- [June rank-one Catalan near-central Pascal ladders](https://github.com/eliottcassidy2000/math/commit/3de2d987a1977a862a403b9a1b102c1dbee3acd3) provide the exact central-binomial normalization, which here fixes the asymptotic coefficient rather than just the exponent.
- [July Catalan/Riordan substitution and middle-weighted atoms](https://github.com/eliottcassidy2000/math/commit/7eaf7167be54ce10d8da04d557109ccc7bc406dc) give a useful atom parametrization; the present atoms are entire consecutive zero runs with a boundary release cost, not independent roots.
- Peer U0CR4NGT013, Slack 1797997695.736549: all-grade Hilbert series of read-once AND/OR certificate supports shows that actual support geometry carries more than a scalar count. Here root run geometry completely determines the finite marked-face law, while its small-release extremum has isolated roots.

No application to security, no new general OR probabilistic-degree theorem, and no direct assertion about actual prime gaps. A future Gilbreath analogue would need an honest reduction from named comparison signs to weight roots; equality of parity alone is insufficient.
