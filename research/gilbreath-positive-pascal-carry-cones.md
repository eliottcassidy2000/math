# Positive Pascal transport and the carry-filtered Gilbreath cone

This extends the [signed mod-four merger](https://github.com/eliottcassidy2000/math/blob/971b2a43d09bcb37b3cb9825a116941b9ed883c7/05-knowledge/results/kaczynski_gilbreath_dyadic_merger_mod_four_20261214.md) in a different direction: an individual apex, arbitrary residue precision, and a positive comparison read instead of a signed arrow. The [dependent comparison hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/2e4ba4689fea108f5545087fd1dcec857e37fe9c/cards/marked-ray-escape/dependent-three-fold-hexagon-glue-defect.md) motivates keeping the hinge as a named overlap read rather than reducing both parents before comparing.

For a tape b and its absolute-difference rows x^(u), write S for horizontal shift and m_(u,j)=min(x^(u−1)_j,x^(u−1)_(j+1)). Exactly
```
x^(u)=(I+S)x^(u−1)−2m_u,
x^(N)_0=Σ_j binom(N,j)b_j − 2 Σ_(u=1)^N Σ_(j=0)^(N−u) binom(N−u,j)m_(u,j).
```
The identity follows from |a−b|=a+b−2 min(a,b) and iteration. The correction weights are all positive. The selected marks are **values of minima**, not an assumption that comparisons or minima follow from the initial residues.

At precision p^h, a site is needed in this transport formula only for the first max(0,h−v_p(2)−v_p(binomial)) digits of its minimum. Take depth N=p^s. The binomial coefficient at remaining depth r and position j has valuation equal to the number of carries in j+(r−j): this follows by applying v_p(n!)=(n−digit_sum_p(n))/(p−1) to the three factorials. Positions across the cone are exactly ordered pairs of nonnegative integers [a,b] with a+b<p^s. Start with carry zero and finish with carry zero. With A=p(p+1)/2 and B=p(p−1)/2, the polynomial counting positions by carries is
```
C_s(z)= ([[A,Bz],[B,Az]]^s)_[0,0].
```
Each matrix entry counts pairs of input digits for its entering and exiting carry. A factor z records an exiting carry. In particular [z^0]C_s=A^s. For k>0 the exact coefficient is
```
Σ_(r=1)^min(k,s−k) binom(k−1,r−1) binom(s−k,r) B^(2r) A^(s−2r).
```
Indeed the k carry ones have r runs with positive lengths, each followed by a zero. Starting and ending such a run cost B each, all other steps cost A. Choose the lengths and then distribute the remaining zeros among the r+1 gaps. This also gives O_(p,h)(s^(max(0,h−v_p(2)−1)) A^s) eligible sites at every fixed nontrivial precision, versus p^s(p^s+1)/2 sites in the whole cone. When h≤v_p(2) no corrections are read.

For p=2, mod 4 uses 3^s sites. Mod 8 uses 3^s+(s−1)3^(s−2) sites (the extra term is zero at s=1); the extra sites each use only one bit. At depth 64 this is 729 and 1,134 sites respectively, out of 2,080. At residual valuation k the actual comparison can still be skipped if both parents already agree or if their minimum is otherwise known modulo the remaining precision. The count is eligibility in the displayed formula, not an information-theoretic lower bound on all algorithms.

Replayed the carry histogram by direct digit addition through s=8 at p=2. For a genuine prime-gap row, all the stated residue formulas apply. They do **not** prove that the residue is the integer apex, or certify a prime wall. An integer comparison can use the same positive kernel: any lower/upper bounds on the named minima give upper/lower bounds on the apex, so reaching an interval narrower than p^h would make the retained residue decisive. The selected cells may still be expensive to find; sparsity of the readout is not sparsity of the computation of the physical cells.
