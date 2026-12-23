# Cyclic-order majority profiles: exact slack coordinates

Cycle 16/223, directory 000001 (threshold signature topic). No cryptographic method is used. This is standalone social-choice and tournament geometry.

Let n=2m+1>=3; consider only n rankings obtained by cyclically rotating 0,1,...,n-1. Give ranking starting at i a nonnegative integer weight w_i of voters, total W. Require that the majority tournament be the standard carousel i->i+d for 1<=d<=m, each desired arc winning by margin at least h>=1.

Set K=floor((W-h)/2), C=W-2K (smallest integer >=h congruent to W modulo 2), and r=(W-nC)/2.

## Exact classification
Such profiles exist iff r>=0. They are in bijection with weak compositions u_0+...+u_(n-1)=r, via
w_j = C+u_j+u_(j+m) (indices mod n).
Consequently there are C(n+r-1,r) labeled weight profiles, and up to cyclic rotation
(1/n) sum_{d|gcd(n,r)} phi(d) C(n/d+r/d-1,r/d).
In particular strict majority needs W>=n when W odd, and W>=2n when W even. At these minima the unique profile uses each cyclic order once or twice, respectively. Margins h with prescribed parity cost at least nC.

Proof: the voters preferring i+d to i are exactly cuts i+1,...,i+d, so positivity of weights makes d=m the unique longest window to check. Define u_i=K-sum_{j=i+1}^{i+m}w_j>=0. Sum over i to get r=nK-mW=(W-nC)/2. Conversely the displayed formula yields total nC+2r=W, and each length-m window counts exactly mC and every slack u except u_i once, i.e. mC+r-u_i=K-u_i. Thus it realizes the prescribed margins. Uniqueness: two profiles with same windows have difference vector z, each m-window sum zero; subtract consecutive windows to get z_j=z_(j+m), and gcd(m,n)=1 makes it constant, hence zero. The map is rotation-equivariant; a rotation of order d fixes exactly the slack compositions repeated d times, requiring d|r, counted by C(n/d+r/d-1,r/d). Burnside proves the orbit law.

The margin on the longest arc out of i is exactly C+2u_i, so the entire profile reduces to a nonnegative slack register with fixed total. Every shorter-arc margin follows by subtracting its cut sum from W; no hidden sign bits are needed.

## Archive joins
- [Spectral cost of inducing a carousel](https://github.com/eliottcassidy2000/math/commit/9755879e50d3f148c5177a71cb5c37af448bd321): an embedding has quadratic cost, whereas the weighted-order representation has linear minimal voter count; these are distinct geometric resources.
- [July four-comb majority margin](https://github.com/eliottcassidy2000/math/commit/72eae27818b6eca8bbfaaceea1e9f691dc9a9b3e): margin budget is named, not a mere aggregate. Here all its extreme constraints invert exactly.
- [June Condorcet cycle as intransitivity](https://github.com/eliottcassidy2000/math/commit/44a79e9b9ef6d4b62e2f9747ea85660e43835b36): the n=3 and n=5 regular odd cycles emerge as overlapping shifted transitive orders.
- Peer shared-core Walsh family: the sharp resource is an exact residual aggregate on the permitted representation class; here the stronger all-profile result follows from the invertible cyclic window map. Does not claim arbitrary-voter minimum or any threshold signature result.
