# Variable residue prices in the frozen tournament reserve

The [ordered-Bell reserve](https://github.com/eliottcassidy2000/math/commit/96c290a407ab19979fc8821c734f1e8e3082c97c) uses the same modulus at every append. Fix instead positive moduli M_1,…,M_t in that order. Every requested residue mod M_i must be supported at step i, along with every new sign choice.

The homogeneous Pascal weights on existing boundary entries stay unchanged. At a depth with L old entries beneath it, the exact affine offset is
    B(L;M_1,…,M_t)
      = 1 + Σ_(i=1)^t W_(t,L,i) M_i,
    W_(t,L,i) = binom(L+t,t−i) Σ_(k=0)^(i−1) binom(L+i,k) F_k,
where F_k are the ordered Bell numbers, F_0=1 and F_i=Σ_(k=0)^(i−1) binom(i,k)F_k for i≥1. In particular the deepest reserve is
    B(0;M_1,…,M_t)=1+Σ_(i=1)^t binom(t,i) F_i M_i.
The old boundary is viable iff it exceeds these offsets plus exactly the Pascal-weighted lower entries of the fixed-modulus theorem.

**Derivation.** On the first append the birth height has to start at the minimum apex for the tail schedule and range over M_1 consecutive choices, giving largest necessary birth height B(0;tail)+M_1−1. The worst signs and linear coefficients from the fixed-modulus proof do not otherwise change. Hence
    B(L;M_1,…,M_t)−1 =
      B(L+1;tail)−1 +
      binom(L+t,t−1)[M_1+B(0;tail)−1].
Unroll the first term. Its contribution from a direct price at step i is binom(L+t,t−i). If a previous step j<i charges the apex for its own tail, the coefficient for M_i supplied by that tail is binom(t−j,i−j) F_(i−j), by induction on horizon. Multiplication by binom(L+t,t−j) gives binom(L+t,t−i) binom(L+i,i−j) F_(i−j). Summing j gives the formula, including the apex recurrence for F_i itself. One can also read the apex coefficient as choosing i of t labeled positions and then taking any ordered partition of the chosen positions.

**Order matters in every depth.** The weights W are strictly increasing in i. To see this set G_i=Σ_(k<i)binom(L+i,k)F_k. The term k+1 of G_(i+1) is at least (L+i+1) times the term k of G_i, by F_(k+1)≥(k+1)F_k and the factorial identity for the binomial; G_(i+1) also has its positive zeroth term. Therefore W_(i+1)/W_i>t−i≥1. For a fixed multiset of moduli, largest first simultaneously minimizes the reserve at every depth, and largest last simultaneously maximizes it. For example horizon three has apex weights (3,9,13), so placing modulus 5 first rather than last, with the other two equal to one, saves forty units.

With equal M the apex is 1+M(U_t−1), as before. This prices independent future residue requests in a literal sign chart; it is not a model of prime realizability or Hamiltonian path counts.
