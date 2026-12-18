# Exact Diophantine threshold for microscopic two-prime shell laws

The [shrinking-shell result](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) gives a power-saving window for fixed prime support. At the finest scale allowed by the mean count, there is an exact criterion in dimension two.

Let a,b>0 with irrational α=a/b. Count positive exponent pairs (n,m) with
```
T−ℓ < c+an+bm ≤ T,
```
where c is fixed and 0<ℓ<b. Record the first share an/T and the scaled log-depth (T−c−an−bm)/ℓ. The following are equivalent:
1. α has bounded continued-fraction partial quotients.
2. For every sequence T→∞ and ℓ→0 with ℓT→∞, the shell count is asymptotic to ℓT/(ab), and the two recorded variables converge jointly to independent uniform variables on [0,1].

If the quotients are unbounded, there are shrinking shells with asymptotically the right total count and uniformly distributed depth, but with **no points at first share ≤ any preassigned θ<1**. Thus the marginal shell law cannot certify the exponent law. No bounded-quotient assertion is made for a specific ratio of logarithms of primes.

## Rotation and the sufficient half

Put t=T−c and N=floor((t−b)/a). For each n=1,…,N there is one possible m=floor((t−an)/b), and that m qualifies iff the fractional part of t/b−nα lies in [0,ℓ/b). Truncating the first share at θ takes an initial block of length θT/a+O(1) when θ<1. Cutting the scaled depth to any fixed subinterval shortens the rotation window by the same factor.

For a bounded-type rotation, a run of N points in any circular interval of length L has count NL+O_α(1+log(2+NL)), uniformly in placement and initial phase. To see this, greedily remove blocks of convergent denominators q_i of size at least 1/L. Each length q_i block is within O(1/q_i) of a translated equally spaced q_i-grid, so contributes O(1) absolute discrepancy. Bounded quotients give O_α(1) blocks at each size, and the denominators grow geometrically every two steps. There are therefore O_α(1+log(2+NL)) such blocks. The remaining block has O_α(1/L) points. Its points are separated by a constant times L, by the bounded-type inequality ||jα||≳_α 1/j, so the remainder contributes O_α(1) discrepancy. Divide by the full main term, which tends to infinity. Applying the estimate simultaneously to the share and depth intervals proves the joint law.

This proof can keep the finite-register extension of [Euler](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md) uniformly for a growing common exponent modulus m_0: under bounded type and ℓT/m_0²→∞, each named residue pair has the same asymptotic ℓT/(m_0² ab), with the same joint law, uniformly over the pair. Indeed imposing the residues rescales T by 1/m_0 up to O(1), ℓ by 1/m_0, and leaves α unchanged; the relative error bounds are uniform, and the normalized share translations are O(m_0/T).

## Unbounded quotients: preserve the total and erase the named share

Take consecutive convergent denominators q,Q with Q/q→∞. Use L=1/√(qQ), so qL→0 while QL→∞. For any fixed θ<1 choose θ' strictly between θ and 1. If p/q is the earlier convergent, the first floor(θ'Q) points nα lie within *one-sided* distance θ'/q of the q-grid, since |α−p/q|<1/(qQ) and the errors have a common sign. The gaps between these containing intervals have width (1−θ')/q. For large q,Q they can fit a circular interval of length L strictly inside.

Choose the fractional part of t/b to place the qualifying window in such a gap. This is always possible with t∈[aQ+b,aQ+2b), since that interval varies t/b over a full turn, while N=Q+O_{a,b}(1). Thus none of the first floor(θ'Q) n addresses hits; in particular every an/T≤θ is absent for large Q. On the other hand a full Q-block at the *next* convergent is within O(1/Q) of a uniform Q-grid, so the count is QL+O(1) in the entire chosen window. The same bound for every fixed relative subshell gives uniform depth. Finally ℓ=bL, T∼aQ, and ℓT→∞, so this defeats even the expected-count criterion at the sharp scale.

The distinction is the same one the [interval-verifier exact rotation seam](https://github.com/eliottcassidy2000/abstract-structures/blob/eaf40536f48ef39201cc185b4190feb561ad2e90/abstract-concepts/interval-verifier-rotation-exact-seam-carry.md) illustrates: the phase average and the named subrange can separate. Here the slow subrange occupies one flank of a much finer uniform grid even though the whole period fills it.

## Synthetic rotation check

For the earlier convergent 13/21 with predecessor 8/13, use a continued-fraction tail A+(√5−1)/2. With b=1, the next denominator Q=21A+13, and L=1/√(21Q), numerical replay at A=16,64,256,1024,4096 gave 4,8,16,32,64 shell points with none in the first half of the share. Expected total counts were respectively about 4.077, 8.039, 16.019, 32.010, 64.005. These are illustrative finite irrational rotations, not evidence about the continued fractions of log-prime ratios. The theorem concerns fixed-support wheel-phase counts, not the frequency of any actual prime gap.
