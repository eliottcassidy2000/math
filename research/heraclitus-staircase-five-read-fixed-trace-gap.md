# Five fixed staircase reads cannot match the five-read feedback stencil

At one bulk point, normalize the derivative by the corrected full squared active amplitude (so a single active name has slope 1/2). Every fixed bank of at most five named sites has first-order TV slope at most **3/2**, strictly below [the independently replayed five-read feedback witness](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md) at **1.5235350568…**. In particular, the strict gap at budget five survives both the quintic and unbounded site separations. This is not an exact fixed-bank optimum.

## A trace bound that retains the quintic

In the [local derivative model](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md), order a fixed bank by its two sheets. Write
```
M(0) = [[0,B],[B^T,0]],    B_(a,j)=2/(π(a−j)),
M'(0) = ww^T,              w=(1,...,1;0,...,0).
```
The sign moments are the principal minors of M. Equivalently, the inclusion kernel is K=(I+M)/2: expand the product of (2η_i−1) and compare the principal-minor expansions. For a bank with r active names I claim the first-order TV slope is at most r/2, regardless of the number of inactive names.

To see this, replace the actual family by K_t=K_0+(t/2)ww^T, which has exactly the same derivative on every cylinder. The finite B is a strict contraction: the full reciprocal matrix has orthonormal rows, by the squared odd reciprocal series on the diagonal and telescoping two shifted reciprocals off it. Any nonzero finite row combination is a nonzero rational function in the inactive location, with distinct simple poles, and therefore cannot vanish at every omitted inactive site. Thus no finite truncation of its row norm attains 1. This makes 0<K_0<I, and K_t is a positive contraction for sufficiently small t>0. By [Lyons' positive-contraction stochastic domination theorem](https://arxiv.org/abs/math/0204325), K_0≤K_t admits a coupling X_0⊆X_t. Consequently
```
TV(X_0,X_t) ≤ Pr(X_0≠X_t)
             ≤ E(|X_t|−|X_0|) = tr(K_t−K_0)=tr(ww^T)t/2=rt/2.
```
The slope is the same from the negative side (finite cylinder derivatives, absolute values). This uses the actual law and every cofactor, not absolute bounds term by term. It controls every five-name bank with at most three active names. Uniform fixed-size local kernel asymptotics transfer the pointwise bound to the bulk window even when the site distances vary.

## Four active names and a separator: at most 9/8

Write b_i=B_(i,j), u_i=b_i−mean(b), E=Σu_i²≤1 (column contraction). Let s_i be the active signs and z the separator sign. No quintic can occur; the raw score is S−zT, with
```
S=Σs_i,      T=Σ_{i<j}(b_i−b_j)^2 s_i s_j
              = S Σ b_i² s_i − (Σ b_i s_i)^2.
```
The uniform z-average of absolute score is max(|S|,|T|). For all four active signs equal, |T|=4E≤4, contributing 4/8 to the raw average. For two signs of each kind, |T|=(u·s)^2, whose conditional average is 4E/3 by permutation symmetry on the zero-sum subspace. This contributes E/2. For a single outlier i, |S|=2 and T=2E−8u_i²; centering gives u_i²≤3E/4. Positive T≤2, and at most one outlier has T<−2, since this would require u_i²>(E+1)/4≥E/2. Thus this sign type contributes at most 1+(4E−2)_+/8≤5/4. Sum the three bounds and divide by two to obtain 9/8.

With no inactive names, the score is simply S and five active signs give E|S|/2=15/16. Four or fewer total names can be padded to five without loss, or bounded directly. Randomizing a fixed bank does not improve the extremum: reveal the independently chosen bank to the reader and average its conditional TV.

The resulting fixed-versus-feedback gap is at least 0.0235350568 in the normalized slope. The stronger experimental lead is that the fixed bank (active 0,2,4; inactive 1,3) has slope 1.26706834; the proof here does not establish that this bank is extremal. The useful distinction is between a *fixed* set, where the trace bounds all reads jointly, and a feedback tree that changes the read kernel from leaf to leaf. No prime-adjacency or Gilbreath conclusion is asserted.
