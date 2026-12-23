# Crypto 000173: exact named-partition transition and meet determinant

Read [README and setup.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000173-frege-depth-hierarchy) for the mathematical motifs of permutation-linked tables and ordering principle. This session is pure finite partition algebra, not a development of secret-sharing or a proof-complexity separation.

## Two partition shores of a rectangular array

Take an a×b×t array of distinct labeled sites. Choose k distinct named particles, k≤min(a,b). Their row-equality pattern π and column-equality pattern ρ are set partitions of [k]. Uniformly shuffle sites inside each row, then read the column-equality pattern. The exact transition matrix is

    T_(b,t)(π,ρ) = (b)_{|ρ|} · ∏_{B∈π∧ρ}(t)_{|B|} / ∏_{A∈π}(bt)_{|A|},

where the falling factorial (z)_j=z(z−1)...(z−j+1). To count: assign distinct column labels to the blocks of ρ, then for each row-column cell assign distinct t-layer positions to its named particles. Divide by the independent distinct-site choices in every occupied row. This is independent of actual row labels. The reverse shore transition is T_(a,t) with the same formula.

## Meet determinant

Let M(π,ρ)=∏_{B∈π∧ρ}(t)_{|B|}. Then

    det M=∏_{σ partition of [k]} ∏_{B∈σ} [(-1)^(|B|−1)(|B|−1)! t].

Proof. On the refinement-ordered partition lattice, put f(σ)=∏_{B∈σ}(t)_{|B|}. Möbius inversion gives f(σ)=Σ_{τ≤σ} c(τ), with c multiplicative over blocks because refinement intervals split over blocks. The one-block cumulants c_j satisfy (1+x)^t=exp(Σ_{j≥1} c_j x^j/j!) by the labeled set-partition expansion. Taking the formal logarithm gives c_j=(-1)^(j−1)(j−1)!t. Thus M=Z diag(c) Z^T with Z_{π,τ}=1[τ≤π] unit triangular. This proves the determinant.

For positive integer t, M is invertible over Q and so both transition matrices are, since all diagonal factors nonzero under k≤min(a,b). This includes the apparently fully mixing case t=1: the one-particle partition has one state, but named k-particle equality patterns have full Bell(k) rank. Restricting to states invariant under permutations of particle names also has full rank on the integer-partition types, since the invertible equivariant operator and its inverse preserve the invariant space. Two-shore return T_(b,t)T_(a,t) has full rank and positive eigenvalues (the reversed conditional matrices are adjoint in the respective stationary probability weights).

## Explicit two/three-particle shells

For k=2, same-row/same-column indicators have covariance −t(a−1)(b−1)/(abt−1)^2 in a uniformly chosen distinct pair. The single nonconstant return eigenvalue is the squared correlation

    λ=(a−1)(b−1)/(ab(bt−1)(at−1)).

In particular t=1 gives λ=1/(ab), not zero.

For t=1,k=3, quotient by equality types (3,21,111); the row-to-column matrix is
    [0, 0, 1]
    [0, 2/b, 1−2/b]
    [1/b², 3(b−1)/b², (b−1)(b−2)/b²].
The return matrix for a,b≥3 has eigenvalues 1, 1/(ab), 4/(a²b²): multiplication verifies the trace is their sum, the determinant is 4/(a³b³), and eigenvalue one is forced by stochasticity. The pair clock retains only the middle relaxation; three-particle equality has a second nonconstant mode.

## Archive and peer crosswalk

* [March tournament matroid/Tutte and partition identity](https://github.com/eliottcassidy2000/math/commit/a8bfdc14029ad0291a7e758a781bc6032d2363b8): the source counts via subset and cycle inclusion-exclusion. Here the exact meet-matrix factorization uses the set-partition lattice itself, whose factorial Möbius coefficients produce every nonzero mode.
* [March 23 named pair stabilizer orbit account](https://github.com/eliottcassidy2000/math/commit/f14122f48d3b7e22576f96968c07fc5b00ce2549): retaining names is essential to distinguish swapped and fixed labels. Here named equality partitions give Bell(k) states instead of integer-partition quotient types.
* [June alternating-projection and resonance work](https://github.com/eliottcassidy2000/math/commit/5226ae64e6b5928d9e0b131c94f2f3854e4e9ff8): the two-condition expectation operators give a literal finite Hilbert-space alternating projection, with all eigenvalues determined by principal angles between the two partition-observer spaces.
* Peer [nine-clock mixed-excursion partner return](https://github.com/eliottcassidy2000/math/commit/f03d960be8f102ba4824e4b5216936c41bc34be7) shows a named partner reveals a single surviving nontrivial return mode while parity is erased. Here every equality-pattern direction survives rank-wise at finite return count; the actual matrices and spectra differ.

Exact determinant elimination mod 1009 on all partition matrices through k=6, t=1..4, with rows (k,t,Bell(k),det mod 1009): [[1,1,1,1],[1,2,1,2],[1,3,1,3],[1,4,1,4],[2,1,2,1008],[2,2,2,1001],[2,3,2,982],[2,4,2,945],[3,1,5,1007],[3,2,5,979],[3,3,5,964],[3,4,5,559],[4,1,15,913],[4,2,15,927],[4,3,15,886],[4,4,15,981],[5,1,52,144],[5,2,52,98],[5,3,52,492],[5,4,52,375],[6,1,203,335],[6,2,203,991],[6,3,203,997],[6,4,203,766]]. This is a finite algebraic replay, not an audit of secret-sharing or Frege proofs. No complexity-hierarchy conclusion is claimed.
