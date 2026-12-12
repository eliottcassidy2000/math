# Sharp smoothing loss with a prime-density clock and no fixed prime divisors

This sharpens the [general signed smoothing obstruction](https://github.com/eliottcassidy2000/translations/blob/00c3c0ee34d2d9d4af75d3b6b1385722e1884d04/dirichlet-grh/sharp-repeated-smoothing-loss-and-signed-cancellations.md). A unit arrival at every integer was not essential. Even after imposing a logarithmic-integral total, prime-sized gaps, coprimality to all fixed primes eventually, and only a single biased character at a chosen modulus, the worst signed inversion loses a power. It gains exactly a logarithmic factor from the thin clock.

Fix an integer r≥1, 0≤β<1 and a modulus M with a specified real nonprincipal character χ on its units. Define S_r f(X)=r X^(−r)∫_0^X (X−t)^(r−1)f(t)dt. Put α=(r+β)/(r+1).

**Theorem.** For a subset of integers with A(X)=Li_2(X)+O(1), any contrast f(X) made by signing each arrival by ±1 (or ignoring some arrivals) satisfies
```
S_r f(X)=O(X^β)  ⇒  f(X)=O(X^α / log(X)^(r/(r+1))).
```
This is sharp even for f(X)=Σ_{n≤X in S} χ(n), with all other nonprincipal M-character sums O_M(1), consecutive gaps asymptotic to log X, and every sufficiently large n in S composite and eventually coprime to every *fixed* prime. This is a synthetic obstruction, not a failure for the actual primes.

## Upper bound by local bounded increments

For |y−X|≤X/2 the arrival count bound gives |f(y)−f(X)|=O(|y−X|/log X +1). Take the rth difference of the r-fold primitive at stride h, and divide by h^r. This averages f over a sum of r independent uniform shifts in [0,h]. Its difference from f(X) is O_r(h/log X+1), and its magnitude is O_r(X^(r+β)/h^r) by the assumed smoothing bound. Choose h=X^α log(X)^(1/(r+1)); it is o(X) and balances the two errors.

## Sharp signed packets under the thinner density

Choose geometrically growing N_j. Put L_j=1/(100 log N_j) and H_j=(N_j^(r+β)/L_j)^(1/(r+1)). Place r+1 disjoint copies of a triangular bump of slope L_j, half-width H_j, at spacing 3H_j near N_j, with signed coefficients 2^(−r)(−1)^i binom(r,i). The packet has height comparable to L_j H_j. Its moments through degree r−1 cancel by finite differences. Hence it contributes nothing to the r-fold primitive after its support ends, and while inside the packet the contribution is O_r(L_j H_j^(r+1))=O_r(N_j^(r+β)). The sum f_0 of the packets has the required smoothing bound and has peaks of the asserted sharp size. Its local slope is at most 1/(10 log x) for x sufficiently large.

Choose inverse-logarithmic-integral clock times t_j from Li_2(t_j)=j, j≥0. The gaps are asymptotic to log t_j by the mean value theorem. Start packets sufficiently late that |f_0(t_{j+1})−f_0(t_j)|≤1 on every clock step. Set A_j=floor((j+f_0(t_j))/2) and give event j a plus sign if A_j−A_(j−1)=1, otherwise a minus sign. These increments really are 0 or 1. Partition the M unit classes by χ=+1 and χ=−1, and cycle through the relevant classes independently on each sign. This gives the sign-compatible prescribed residue a_j, with each individual residue count in a sign bank differing from its equal share by less than one.

Finally realize event j at an integer n_j≥t_j. It must be a_j mod M; also require n_j≡1 mod each prime ℓ≤k_j not dividing M, and n_j≡0 mod one prime P_j>max(k_j,M). Take k_j slowly increasing, e.g. the largest integer with k_j!≤(log t_j)^(1/3) for sufficiently large j, and use a prime P_j≤2k_j once k_j≥M (Bertrand). The Chinese remainder modulus is at most M·k_j!·2k_j=o(log t_j), so take the first allowed integer, delaying each event by o(log t_j). Eventually the events are in their original order with gaps asymptotic to log t_j, and n_j≥P_j+1 is composite. Every fixed prime is eventually avoided: if it divides M, a_j is a unit, and otherwise it eventually appears among the prescribed residue-one primes, while P_j tends to infinity. Finite early events are harmless.

At most one clock event is missing at any large time, so the resulting total is Li_2(X)+O(1). Uniformly in X the contrast differs from f_0(X) by O(1) (rounding, one clock step, and the slow slope). A normalized positive smoothing kernel changes that error by only O(1), which is allowed also when β=0. At any time, the class a mod M has count
```
A(X)/φ(M) + χ(a) f(X)/φ(M) + O(1).
```
Orthogonality gives O_M(1) for every nonprincipal character except χ. Thus the sharp loss coexists with exact prime-like total and a solitary unsmoothed residue error.

Coprimality at all fixed primes and the correct total cannot substitute for the Euler product or a genuine arithmetic cancellation input. The same sign and residue counts can be read by the [unweighted regular tournament tower](https://github.com/eliottcassidy2000/translations/blob/d2e877b609416afa9b3bff45f46a73f97ad6df47/dirichlet-grh/unweighted-chan-pak-three-cards.md).

## Simultaneous readout

For each fixed k≥1 the same sharp synthetic feed works when every order r≥k is observed together at scale X^β. Use the sharp construction for the smallest order k. The k-fold primitive is O(X^(k+β)), and integrating r−k more times yields O_r(X^(r+β)); equivalently the higher normalized kernels are positive averages of the order-k normalized read. The raw peaks still have the thin-clock order X^((k+β)/(k+1))/(log X)^(k/(k+1)). This does not promise the stronger improving exponents of [the discrete Prouhet construction](https://github.com/eliottcassidy2000/translations/blob/d7eef1f943a143549766bb7efaa123a6a7b827d6/dirichlet-grh/simultaneous-order-prouhet-obstruction.md).
