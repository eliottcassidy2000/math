# Ramanujan Gram hierarchy and exact finite-window conditioning

Extends the [signed Ramanujan Gram and critical Möbius dilation obstruction](https://github.com/eliottcassidy2000/math/blob/399f620f8f879e1be122f35e0b8356a4bd4d1cd7/05-knowledge/results/ramanujan_binary_gram_critical_dilation_20261209.md) and the [weighted tournament Gram recovery](https://github.com/eliottcassidy2000/math/tree/863a412b4c1c1d9f8dc61afa79dea68381a721ad/05-knowledge/results/tournament_gram_binary_tomography_20261209).

## Any fixed number of honest local binary tests can miss the negative mode

Fix \(k\ge2\) and \(2k\) named test rows, split into \(k\) even-indexed rows and \(k\) odd-indexed rows. Let \(v_i=(-1)^i\). Prescribe
\[
G=(2k-1)I+J-vv^\top .
\]
The row sizes are \(2k-1\), overlaps zero on the same side and two across. All subsets of at most \(k\) rows have an **actual binary realization, even with those rows' named diagonal ones**. Allocate two common columns privately for each opposite-side pair; these columns touch no other rows. A row has at most \(k-1\) opposite-side partners, so at least one additional private column remains available for its fixed diagonal. Fill any remaining requirement with more private columns. Reserve the \(2k\) diagonal labels and take a host of width \(2k+k(2k-1)\), padding the respective matrices to squares; all local realizations fit the same named host. The rest of each square can have singleton diagonal rows. Each local Gram is strictly positive: on a subset with \(a+b\le k\) the smallest eigenvalue is \((2k-1)-2\sqrt{ab}\) when both sides occur, and is \(2k-1\) otherwise.

The full block has eigenvalue \(-1\) on \(v\). This is a literal negative Ramanujan mode, since \(v_iv_j=c_2(i-j)\); on the cyclic group of order \(2k\), \(2k I=\sum_{d\mid2k}c_d(i-j)\). Thus every \(k\)-view can come from a genuine reflexive binary square but these data cannot all come from *one* square. The [two-triangles-plus-diagonal codec](https://github.com/eliottcassidy2000/math/blob/fdc3a80fee2bda9ba7945a7d902f05ef7a307f6b/05-knowledge/results/simplex_tournament_mod18_20261205/TWO-STAIRCASES-LINE-ALGEBRA.md) is a count of independent slots, not a guarantee that the proposed Gram entries jointly use those same slots.

### A physical tournament remedy for one missing signed channel

For a core tournament let \(M_{ij}\) count ordered two-path covers, first path ending at \(i\) and second starting at \(j\). The [one-apex cut response](https://github.com/eliottcassidy2000/math/blob/78b52e21ce0bb99eba48e1764ec195adc27d52ca/05-knowledge/results/chanpak_all_contact_cut_response_and_no_induced_plus_two_20261209.md) recovers the symmetric part \(M_{ij}+M_{ji}\). Now add apices \(v,w\): \(v\) beats the core except \(X\), and \(w\) loses to the core except \(Y\). Let \(\Delta(X,Y)\) be the Hamiltonian-path count with \(v\to w\) minus that with \(w\to v\). Only paths using the mutual arc contribute. Their internal block placements give \(\sum_{i\in X,j\in Y}M_{ij}-\sum_{i\notin Y,j\notin X}M_{ij}\); endpoint placements depend on at most one of \(X,Y\). Therefore the named mixed difference
\[
\Delta(\{i\},\{j\})-\Delta(\{i\},\varnothing)-\Delta(\varnothing,\{j\})+\Delta(\varnothing,\varnothing)=M_{ij}-M_{ji}.
\]
Together these ordinary tournament probes recover the full directed response tensor. Neither a symmetric Gram nor a scalar path count was being claimed to determine the entire underlying tournament.

## Finite height makes the Dirichlet inversion exact, not well conditioned

Under the log unitary for \(L^2(x^{18}dx)\), \(n^{-10}f(x/n)\) becomes \(n^{-1/2}\) times a shift by \(\log n\). On \(L^2[0,L]\) (functions zero outside), let \(S_a f(t)=f(t-a)\) inside the window and
\[
M_L=\sum_{n\le e^L}\mu(n)n^{-1/2}S_{\log n},\qquad
P_L=\sum_{n\le e^L} n^{-1/2}S_{\log n}.
\]
They are exact mutual inverses, by Dirichlet convolution. Equivalently, \(M_L=I+R\), with every nonidentity shift at least \(\log2\), so \(R^j=0\) when \(j\log2>L\). This is the finite path-of-least-resistance recursion: strictly causal and terminating. The cost of the recursion is separate.

In fact
\[
e^{-L/2}\|P_L\|\longrightarrow1,\qquad
e^{-L/2}\|M_L\|\longrightarrow6/\pi^2.
\]
To remove the signed phases in \(M_L\), modulate by \(e^{i\xi t}\). By unique factorization and Kronecker approximation, the finitely many needed prime phases can simultaneously approach \(-1\), converting \(\mu(n)\) to \(|\mu(n)|\) on the active shifts in operator norm. The norm is exactly the norm of the positive \(|\mu|\) operator: the other inequality follows from entrywise domination on \(|f|\).

For either positive operator \(T_L\) write its weights \(c_n n^{-1/2}\) and \(A(X)=\sum_{n\le X}c_n=\delta X+O(\sqrt X)\). Here \(c_n=1\), \(\delta=1\), or \(c_n=|\mu(n)|\), \(\delta=6/\pi^2\) (the latter follows from squarefree Möbius inversion). The left and right Schur functions are \(h_{\rm in}(s)=e^{-s/2}\), \(h_{\rm out}(t)=e^{(t-L)/2}\). Their forward and adjoint ratios are \(e^{L/2}e^{-t}A(e^t)\) and \(e^{L/2}e^{-(L-s)}A(e^{L-s})\). Discard \(n<e^{L/2}\) with norm \(O(e^{L/4})\); in the remainder either the ratio vanishes or its argument lies beyond \(e^{L/2}\), so both ratios are at most \(e^{L/2}(\delta+O(e^{-L/4}))\). Weighted Schur gives that upper bound including the discarded part. The untruncated bilinear test is
\[
\langle h_{\rm out},T_Lh_{\rm in}\rangle
=e^{-L/2}\int_0^L A(e^t)\,dt
=\delta e^{L/2}+O(1),
\]
while the product of the test-vector norms is \(1-e^{-L}\). This gives the limits and an \(O(e^{-L/4})\) error in the normalized norms. Their ratio consequently recovers \(6/\pi^2\), and their product (the inverse condition number cost) grows as \((6/\pi^2)e^L\). Doubling the original dilation-coordinate ratio adds \(\log2\) to \(L\), so asymptotically doubles the condition number. The occurrence of \(\pi\) comes from squarefree packet density, not from a fit to a prime-margin decimal. This is a worst-case \(L^2\) statement, not a lower bound for the specific prime vector.

## Keep the two numerical margins in the same units

In the [24p/25 calibration](https://github.com/eliottcassidy2000/math/tree/2a989bb3fb7c38d1ab516bc84872515348fc39bd/05-knowledge/results/rh_24_25_correction_and_prime_gap_debt_20261209), the raw outgoing-knot defect is strictly below \(-0.0006p^{3/2}\) infinitely often, while the certified sufficient correction is **\(0.049p^{3/2}\)**, not \(0.0049p^{3/2}\). Those results alone neither establish nor refute sufficiency of \(0.0049p^{3/2}\). Both quoted rates use \(p=Y\), not \(X=24p/25\). The \(49=25^2-24^2\) is exactly present in the old integer kernel; shifting its decimal place is not a mathematical operation on that proof. The new condition estimate explains why nominal coefficient decay is not enough to shrink the numerical margin. A prime-specific weighted or nonlinear observable is required to avoid the worst-case aligned phases.
