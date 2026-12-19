# Actual prime-anchored parity needs unbounded linear memory

This strengthens the [infinitely many odd half-height apices](littlewood-gilbreath-left-pascal-support-and-exact-wall-debit.md) conclusion. It uses [Shiu's theorem on strings of congruent primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705), not a pseudorandomness hypothesis.

Index the odd primes starting with 3 as p_0,p_1,..., and take a_i=(p_(i+1)−p_i)/2 mod 2. Let b_t be the parity of the half-gap bulk apex adjacent to the wall at 2 after t difference steps. Since absolute difference reduces to XOR, b=Pa, where (Pa)_t=Σ_i binom(t,i)a_i over F₂. This is an exact read of the even bulk next to the marked odd wall, not the parity of the odd wall itself (that parity is always one).

For any sequence x write H_n(x)=(x_(i+j))_(0≤i,j<n). For the n-by-n triangular Pascal matrix P_n, Vandermonde gives
```
H_n(Px)=P_n H_n(x) P_nᵀ .
```
In particular the ranks and determinants of all initial Hankel sections agree. This is a congruence of bilinear forms, not a claim that the corresponding symmetric forms are positive. More generally for the forward shift E, (I+E)P=PE over F₂, so
```
H_n((I+E)^r b)=P_n H_n(E^r a) P_nᵀ .
```
The shifted certificate can therefore be made directly from one marked collection of wall values.

For every m, Shiu gives an arbitrarily long consecutive run in the residue class 1 mod 4, hence m half-gap parity zeros in a row. The run eventually exits (there are infinitely many primes 3 mod 4 by the elementary Euclid argument for this class), and the exit produces a one. Use the last m zeros: for some r we have a_r=...=a_(r+m−1)=0 and a_(r+m)=1. Now H_(m+1)(E^r a) has zeros before the anti-diagonal and ones on it, so its determinant is 1. No hypothesis about the entries after the exit is needed. The same certificate is nonsingular on the corresponding transformed wall sample. Moreover this shifted matrix is a submatrix of the initial H_(r+m+1)(a), so the initial wall Hankel ranks themselves are unbounded.

Consequences: neither exact half-gap parity tape nor exact left bulk parity tape admits a finite-dimensional autonomous linear state realization or even an eventual constant-coefficient linear recurrence over F₂. In fact any eventual recurrence over a finite field makes the tail periodic, and a periodic sequence plus a finite prefix has bounded Hankel rank. Thus no deterministic autonomous finite-state clock can emit this exact binary read. This does not rule out finite-state channels with an external input, time-dependent rules, or nonlinear compression that does not reconstruct the tape. It says nothing about whether the integer bulk heights are at most one.

Finite fixture: the 13 consecutive primes from 241603 through 241771 are all 3 mod 4, then 241781 is 1 mod 4. At zero-based odd-prime index r=21353 this gives the gap word 0000000000001 and a rank-13 certificate. An exact Pascal transform and (I+E)^r read on the genuine prime gap stream reproduce rank 13.
