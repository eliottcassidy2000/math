# Cyclic 51/223 — 000016: two elliptic Frobenius recurrences count the four-root Rule90 shore split
Source: [pinned group-map opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000016-fast-hash-to-group-p384-p521/README.md), high-level finite-field geometry only. Independent cellular-automaton analysis, extending Hadamard's [quadratic-time shore split](https://github.com/eliottcassidy2000/math/commit/5e2d0f8662cd9a5de317cc3274e8fd8a3ce24236), not a hash-to-group method.

Let q=4^m and D be Rule90 on the two rings q−1 and q+1. As in Hadamard's dictionary, each λ∈F_q^* labels a pair of eigenlines on the reciprocal-trace shore determined by Tr_{q/2}(1/λ). Replace D+D² by D+D⁴. For nonzero μ=λ⁴+λ, the four roots form an affine F4-coset outside F4. We count fibers with shore counts (4,0), (3,1), (2,2) up to exchange of shores (corresponding eigenline multiplicities 8|0,6|2,4|4).

Define χ(x)=(-1)^Tr(x), K(a)=sum_{x≠0} χ(x+a/x), S=Σ_{a∈F4*} K(a), T=Σ_{a∈F4*}χ(a)=3 for m even and -1 for m odd. Let Q=q/4−1 total nonzero fibers. Then the EXACT three counts are
    odd (3:1) O=(q-3-S)/8,
    pure (4:0) P=(q+3S-11-4T)/32,
    even balanced (2:2) Q-O-P.
Moreover S is determined by TWO order-two Frobenius recurrences over F4:
    S=-[U_m+2V_m],
    U_0=V_0=2, U_1=-3, V_1=1,
    U_m=-3U_(m-1)-4U_(m-2),
    V_m=V_(m-1)-4V_(m-2).

## Proof
For a coset C, set L_C=Σ_{λ∈C} χ(1/λ). Its product of four signs equals χ(1/μ) because λ⁴+λ+μ has derivative1 and sum of inverses of its roots is 1/μ. Thus odd fibers are exactly product -1. The possible μ are precisely the relative-trace-zero elements to F4. Orthogonality gives sum_{μ≠0, relative trace=0}χ(1/μ)=(S-1)/4, proving O.
Next
    Σ_C L_C² = Σ_{λ∉F4} Σ_{c∈F4} χ(1/λ+1/(λ+c)).
For c=0 the contribution q−4. For c≠0, put x=λ/c. The summand is χ(c^-1/(x²+x)). Summing over x≠0,1 gives -1+K(c^-1), since u=x²+x is two-to-one onto trace-zero u and the nonzero u sum is (-1+K). Remove the remaining two F4 elements, whose u=1, subtracting 2χ(c^-1). Hence Σ_C L_C²=q−7+S−2T. Since L_C²=16 for pure,4 for odd,0 for balanced, solve for P and balanced.
For a≠0, E_a:y²+xy=x³+a² is nonsingular, and dividing by x² shows #E_a(F_q)=q+1+K(a): the trace of a²/x² equals trace(a/x), with one point at zero and at infinity. Over F4 the three K values are 3,-1,-1; the nontrivial two are conjugate by squaring. Thus the F4 Frobenius traces are -3,1,1 and give the two recurrences. This is a finite-field elliptic point-count identity, not a rational-rank or BSD test.

## Replay
Enumerate F_(2^s) for s=2,4,6,8,10,12, checking explicit field inverses, relative trace fibers, signed reciprocal characters, K sums and recurrences. The unsigned counts (pure,odd,balanced) are:
- q=4: (0,0,0), S=1
- q=16: (1,0,2), S=13
- q=64: (3,6,6), S=13
- q=256: (7,32,24), S=-3
- q=1024: (15,150,90), S=-179
- q=4096: (133,504,386), S=61
The signed split between 4:0 and 0:4 or 3:1 and 1:3 is not determined by these two moments alone.

## Three connections
- [Sparse Witt carry and Kloosterman elliptic optimum](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/05-knowledge/results/witt_sparse_carry_optimal_kloosterman_elliptic_20261210.md): Frobenius sums correct an exact binary carry distribution.
- [Norm-circle elliptic twist fibers](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/norm-circle-elliptic-twist-fibers.md): reciprocal trace controls the real named shore allocation.
- [Snub-cube Rule90 mirror readout](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/riemann-snub-cube-rule90-two-site-mirror-readout.md): the 3+1 tetrahedral split and 2+2 pair split are now named four-root spectral counts, not merely numerical echoes.
No assertion about the central Rule30 column, prime data or absolute shtuka follows.
