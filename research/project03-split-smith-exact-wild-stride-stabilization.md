# The split Smith profile stabilizes exactly at floor(log_p N)

For a single split branch of length N+1, let λ_j(s) be its ordered Smith exponents, with s=v_p(d) and ρ=v_R(p). Complementary minors give the [weighted Vandermonde formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16d993c72526218748ad9afc370979c5c8a57670/sources/project03-single-wild-jet-complete-smith-via-weighted-p-ordering.md). There is an exact onset for affine dependence on the wild stride:
```
λ_j(s)/ρ = s·j + c_j(p,N),     every j=0,…,N,
                   exactly in the range s >= floor(log_p N).
```
Here N≥1 and the constants are the stable corrections. In particular at each subsequent step the entire marked split Smith list grows by (0,1,…,N) p-digits. This is a statement about the original, unscaled Smith exponents. Equality of [normalized column lattices](https://github.com/eliottcassidy2000/math/blob/50891528af34a697bf0f90892ae243cd6e4ba6af/research/project03-normalized-jet-logarithmic-marked-lattice.md) alone does not imply it.

## The stable weighted problem

A unit substitution in the input lets us take d=p^s. At the step with a compulsory seeds, let J have N+1−a physical labels. Up to the row-normalizing factors, its cost is
```
sum_(j in J) sum_(0<=k<a) v_p(j−p^s k)
   + sum_(i<j in J) v_p(j−i).
```
At a=0 this stage does not depend on s. For a≥1 the seed 0 is compulsory. If p^s>N, every nonzero physical label sees exactly a·v_p(j); so the stable objective is the same problem with a coincident marks at 0 and physical candidates 1,…,N. Coincident marks are only a description of the **external weights**; no self-energy for those marks is used. Thus all inverse partial sums, after subtracting their linear row-normalization terms in s, are constant. Subtract successive partial sums to get the displayed affine profile.

## The threshold case p^s <= N < p^(s+1)

Put P=p^s and n_0=floor(N/P)+1, the original population of residue zero mod P among 0,…,N. At the threshold, labels not in residue zero keep their stable weights. For j=P b with 1≤b<p, the weight is still a·s if b≥a: all nonzero b−k then lie strictly between 0 and p. If b<a, j is forbidden. We need an optimum of the stable problem that avoids these forbidden labels.

In the coincident-mark model, count current populations as the a marks plus selected labels, and original populations as the full interval of N+1 physical labels. The two totals agree. While the zero class mod P is overfull and contains a selected physical label y, climb from that class to the first residue-tree ancestor which is not overfull. In a different child there is a class with a current deficit. Follow deficit classes to depth s. The chosen depth-s class contains an unselected physical label z, since it is a nonzero class and carries no compulsory mark.

Exchange y for z. At any depth on the two exclusive paths, removing y saves current population minus one in its class and inserting z pays current population in its class. The former is at least the original y-population, the latter at most original z-population minus one. Original residue populations at any one depth differ by at most one, since they come from consecutive integers. So this exchange never raises the cost. There is no physical-pair or physical-to-mark cost beyond depth s: N<pP and all nonzero physical labels have valuation at most s. Hence a stable optimum can be chosen with at most max(0,n_0−a) selected zero-class labels. Within residue zero mod P these physical labels are interchangeable in the stable objective, so pick only b≥a; there are exactly max(0,n_0−a) such labels. For s=0 the single residue class has population N+1 already, and the same interchangeability works directly, since then N<p.

This exhibits an allowed optimum for the actual threshold weights. Conversely those weights restrict the stable problem without lowering any allowed weight. The minima agree for every a, proving stability at the claimed onset rather than one p-level later.

## Sharpness from the first nonconstant factor

The first Smith exponent is zero from the constant column. The next exponent divided by ρ is the least valuation of any nonconstant coefficient of Y=(1+T)^(p^s)−1: the other columns are its powers and cannot lower the minimum. For 1≤i≤min(N,p^s),
```
v_p binom(p^s,i)=s−v_p(i),
```
by binom(p^s,i)=(p^s/i)binom(p^s−1,i−1) and Lucas. Thus λ_1(s)/ρ=max(0,s−floor(log_p N)). Below the threshold, λ_1(s)/ρ−s=−s rather than its stable value −floor(log_p N). The entire stable profile cannot start earlier.

This is a local comparison inside one normalized basis choice for a tame-split branch. The argument uses the consecutive physical labels and should not be assumed for arbitrary sparse reads or global arithmetic gluing.
