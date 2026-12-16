# A modular vertex-sharing lower bound from ranks of physical cuts

[Euler's integer readout](https://github.com/eliottcassidy2000/math/blob/857abb53d1973de39787cea2edf3095584682c1f/research/rh-witt-raw-tap-vertex-sharing-determinant-obstruction.md) forces disjoint singleton cycles, but gives a real mod-2 escape through a mixed cycle. A different obstruction survives reduction: the ranks of the matrices of paths that cross each physical layer.

## Model and result

Work over a field F (thus also by reduction for a prime-power congruence, if the singleton marks stay units). The disabled-tap baseline is a finite unweighted digraph with an integer height h on vertices, every baseline edge raising h by one. There is one optional edge a_i→b_i per tap i, and use t=z^L, where z weights one edge. Require the raw determinants with each selected singleton and pair enabled, through degree D in t, to be respectively 1−c_i t^i and (1−c_i t^i)(1−c_j t^j), with each c_i nonzero in F for the taps used. Suppose the selected bank of r taps satisfies all pair sums ≤D and each i≤D.

For a physical layer u, let n_u count the intervals [h(b_i),h(a_i)] containing u. Then its number of vertices is at least ceil(sqrt(n_u)). In particular the whole graph needs at least
  ∑_u ceil(sqrt(n_u)) ≥ L(∑_i i)/√r.
For i=M,2M,...,qM with q=floor((D+M)/(2M)) and q≥1 (and singleton degrees in range), that is L M q(q+1)/(2√q), of order LD^(3/2)/√M when D/M grows. This is weaker than the integer quadratic bound but still excludes a linear-size carrier in this height model for fixed M. No unit singleton condition is inferred from an invisible factor with its coefficient already zero.

## Proof

Let K_ij count baseline paths b_i→a_j, reducing counts in F. Since every baseline edge raises integer height by one, every such path has length h(a_j)−h(b_i), regardless of routing. The determinant identity for finitely many rank-one updates gives, with independent tap variables x_i,
  det(I−z A_enabled)=det(I−diag(x_i) B(z)),
  B_ij(z)= sum of z^(1+length) over baseline paths b_i→a_j.
Here det(I−z A_baseline)=1 by acyclicity; alternatively expand paths in (I−z A_baseline)^−1. The coefficient of the enabled pair is the corresponding 2×2 principal minor. A unit singleton implies h(a_i)−h(b_i)+1=Li and K_ii=c_i. Both terms of the 2×2 minor have exponent L(i+j) by telescoping the heights. The exact pair product now forces K_ij K_ji=0 in F. The paths can exist in both directions as integer counts, but at least one of the two counts vanishes in F.

For S the taps whose intervals contain u, every path b_i→a_j with i,j∈S factors uniquely at its vertex of height u. Hence K_S factors through a vector space of dimension the number of vertices at u. Meanwhile K_S∘K_S^T is diagonal with entries c_i², so has rank |S|. If K_S has rank s, expand it as s rank-one matrices; its entrywise product with its transpose is the sum of at most s² rank-one matrices. Thus s²≥|S|. Each tap contributes exactly Li physical levels to ∑_u n_u, and sqrt(n_u)≥n_u/√r.

## The higher-order check

If all enabled-subset determinants are guaranteed, and at a particular layer u the covering tap degrees have total at most D, their entire path matrix is nonsingular: the full principal-minor coefficient has exponent L times that total, and equals the product of the singleton coefficients. The layer then needs n_u vertices, not sqrt(n_u). More generally take any subset of covering taps with total degree ≤D and apply the same argument. This is the same distinction as [pooled higher-order phase reads](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md): a read calibrated for pair terms alone does not automatically read all faces.

Euler's common-root two-tap witness admits the required integer heights (give x height 0, both b's height 1−L, and a_i height (i−1)L). It still passes this rank check and disproves any claim that disjointness follows modulo 2. What the proof excludes is making *all* physical cuts arbitrarily thin at once under a height-increasing baseline with unit singleton marks. It does not constrain nonlayerable baselines, height-normalization rules, nonlinear precompilation, or RH.
