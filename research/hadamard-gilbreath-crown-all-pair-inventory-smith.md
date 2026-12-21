# All-pairs inventory weighting of the wheel crown

Hardy's [representative-prefix inventory matrix](https://github.com/eliottcassidy2000/math/blob/553627fde3e7bddc3c4debe30300f10cba2395d5/research/hardy-gilbreath-crown-symmetric-inventory-smith.md) counts compatible suffixes for **one** prefix of each inventory. If instead we count **all** compatible ordered prefix–suffix pairs having the two specified inventories, the Smith law changes. At K crown sites the all-pair matrix is integrally equivalent to the following diagonal, indexed by a+b+c=K:
   
    multinomial(K; a,b,c) * 2^c.

These are diagonal entries for Smith computation, not necessarily already in divisibility order. Sort their valuations at each prime separately to get the Smith factors.

Indeed let u_I be the sum of sequence basis vectors of a fixed inventory I in the K-fold tensor lattice. The desired matrix is the bilinear pairing u_I^T A^(tensor K) u_J, with A the 3-by-3 crown. If A=U D V for integral unimodular U,V and D=diag(1,1,2), the maps (U^T)^(tensor K) and V^(tensor K) preserve the lattice of orbit sums and act unimodularly on it: they and their inverses commute with the permutations. For D the inventories are mutually orthogonal. Each sequence of inventory (a,b,c) has weight 2^c, and exactly the multinomial number of sequences lie in its orbit. This proves the integral equivalence without dividing orbit sums.

Consequences:

* The rank over F_2 is exactly 2^popcount(K): an odd entry needs c=0, then Lucas leaves precisely the binary submasks of K as a.
* Over F_p for odd p, the rank is product over the base-p digits e of K of binomial(e+2,2), because a multinomial is a unit exactly when there is no digit carry.
* If K=2^r, r>=1, the largest 2-primary elementary factor is 2^(K+r−1). In fact the exponent of any entry is v2(K!)−v2(a!)−v2(b!)+popcount(c). For c<=K, popcount(c)<=r and v2(K!)=K−1. The inventory (1,0,K−1) attains equality.

Thus in the eight-site example the all-pair matrix has rank 45 over Q, but only **2** over F_2, and a largest 2-primary factor **1024**, instead of rank 9 and largest 2-primary factor 256 for a single representative-prefix count. Both start from the same marked crown tensor; only the counting convention changes.
