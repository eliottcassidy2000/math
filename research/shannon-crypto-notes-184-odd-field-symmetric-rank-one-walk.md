# Odd-field rank-one symmetric walk: mod-four spectral split

Circular pass 13/223. [Source 184](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000184-pcp-by-determinants) claims a determinant-based PCP and uses rank-one matrices as mixing directions; read intro, directions and minors/code lemma. No PCP verifier implementation or formal build. This is a standalone finite random-walk result extending the peers' even-field rank-one spectra to an odd-field signed step.

Let q be an odd prime power. On the additive group Sym_n(F_q), add ±uu^T with independent uniform u∈F_q^n and fair sign (zero permitted). Use a fixed nontrivial additive character ψ of F_q. Every character of the group is indexed by a symmetric matrix B via ψ(tr(BX)), since 2 is invertible. Its eigenvalue is
```
λ_B = Re E_u ψ(u^T B u).
```
For rank r>0, congruence diagonalizes B into nonzero diagonal d_1,…,d_r and a zero part. Summing each coordinate gives λ_B=Re[(G/q)^r χ(∏d_i)], where G=Σ_t ψ(t²), χ is the quadratic character. The standard elementary Gauss sum identity G²=χ(−1)q follows from summing ψ over F_q and using character orthogonality; also |G|=√q and conjugate G=χ(−1)G. Thus:
- q≡1 mod4: |λ_B|=q^(−r/2) for ALL nonzero ranks.
- q≡3 mod4: odd ranks have eigenvalue zero, and even ranks have magnitude q^(−r/2).
The sign for even r is χ(∏d_i)χ(−1)^(r/2); for q≡1 odd r include the sign of the chosen real Gauss sum.
In particular, for n>=2 the nontrivial spectral radius is q^(−1/2) or q^−1 respectively (for n=1 in the second case it is zero). The ± step is essential for killing odd ranks in q≡3, and no analogous sign cancellation occurs in q≡1. This is a literal mod-four geometry effect, not Bott periodicity itself.

**Exact chi-square distance.** Let A(n,r) be the number of symmetric forms of rank r, with A(n,r)=[n choose r]_q times the number of nonsingular symmetric r×r forms. This follows by choosing the radical, and then choosing a nondegenerate form on its quotient. Starting at zero, after t>=1 steps the exact chi-square distance from uniform is
```
Σ_{r in R} A(n,r) q^(−rt),
R={1,…,n} if q≡1 mod4, or positive even r<=n otherwise.
```
The formula is Parseval on the additive group. No group order approximation is needed to see a bounded-width cutoff. For fixed q the Gaussian binomial estimate gives A(n,r)≤C_q q^[r(2n−r+1)/2] (count all symmetric r×r forms and bound the Gaussian binomial product by ∏_{j>=1}(1−q^−j)^−1). At t=n+c,
```
χ² ≤ C_q Σ_{r>=1} q^(−cr−r(r−1)/2),
```
which tends to zero uniformly in n as c→∞. Before t=n−c, the rank of the matrix is <=n−c. Under the uniform measure the probability of that event is at most C_q Σ_{d>=c}q^(−d(d+1)/2), by the same rank count and total q^[n(n+1)/2]. Thus total variation tends to one uniformly as c→∞ before n−c, and tends to zero after n+c. This is a bounded-window cutoff at n in both odd congruence classes, but the actual surviving character shells differ.

An alternative step chooses c uniformly from all F_q and adds c uu^T. It gives eigenvalue exactly Pr[Q_B(u)=0] rather than the real Gauss product; the ubiquitous 1/q term changes chi-square behavior, so it must not be silently substituted for the signed-unit walk.

Archive roots:
- [binary-size-transfer-and-logarithmic-density-drop.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-size-transfer-and-logarithmic-density-drop.md)
- [collatz-first-drop-dyadic-tree-odd-pell-orbit-audit.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-drop-dyadic-tree-odd-pell-orbit-audit.md)
- [chord-staircase-parity-compiler-and-two-descent-thresholds.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chord-staircase-parity-compiler-and-two-descent-thresholds.md)
Binary-size transfer retains a shell-average but not the dated local deletion: likewise mixing cutoff alone does not identify individual rank sectors. The marked Pell phase tests exact residue classes before concluding a crossing, and the chord parity compiler distinguishes the order of returns. The selected sign measure here is the exact mark deciding whether odd ranks survive. No stronger PCP constant or general prime statement follows.
