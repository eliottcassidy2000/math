# A third Mersenne block removes the central histogram hole, but leaves a quartic bias

The [two-block complement obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/290920d6a17c483d9b9136aedc2b5b0e6c239bff/abstract-concepts/fixed-digit-histogram-mersenne-complement-obstruction-twin-carries.md) has a typical histogram with a completely missing residue. With **three** blocks, the same real suffix behaves differently. Write n=8W+3 and let 2W+1 be a binary word of length 3L, with its units bit fixed at one. Put q=2^L−1 and let w be the total weight of the 3L-bit word (one more than the weight of W). The mark q|n+1 is precisely q|(2W+1).

* For every w from L to 2L the mark occurs; there is no complement hole in this weight band.
* Uniformly for |w−3L/2|=O(sqrt L), its frequency conditional on weight w is (1+o(1))/q.
* At the larger scale w−3L/2=c L^(3/4)+O(1) for fixed real c, the ratio to 1/q tends to **exp(−16c^4/27)**.

This concerns integer counts on a marked residue, not simultaneous primality.

## Exact transfer

Break the word into three L-bit blocks and add corresponding columns. Let h_i count the ones in column i and a_i be the incoming circular carry. A residue-zero word admits cyclic carries satisfying h_i+a_i=2a_(i+1). The initial carry equals the sum of the three block integers divided by q, by telescoping; conversely with an integral initial carry, ordinary column addition gives this unique cyclic sequence. Constant carries 0 and 3 are the all-zero and all-one endpoints. No other cyclic state can visit 0 or 3, since only the same state and its extreme h can enter either. Thus use states 1 and 2. The sum of the carries equals w, so a transition a→b has weight binom(3,2b−a) z^b. At column zero one of the three bits is already one, replacing the coefficient by binom(2,2b−a−1). The exact counting polynomial for the marked odd words is
```
z^(3L) + tr(M0(z) M(z)^(L−1)),
M(z)  = [[3z,z²],[z,3z²]],
M0(z) = [[z,z²],[0,2z²]].
```
The all-zero endpoint is removed by the units bit. Every circular word in the two states is possible without the pin. With the pin, for any nonconstant state word there is a rotation at which the column-zero transition is not 2→1; the two constants are also legal. This proves the no-hole weight claim.

## Central and moderate deviation

The leading eigenvalue at z=e^u has
```
λ(e^u) = e^(3u/2) [3 cosh(u/2)+sqrt(9 cosh²(u/2)−8)],
log λ(e^u) = log 4 + (3/2)u + (3/8)u² − (13/64)u⁴ + O(u⁶).
```
At u=0 the pinned amplitude in tr(M0 M^(L−1)) relative to λ^L is exactly 1/2: use the all-ones Perron projection divided by two and λ=4. The reference count of all unit-pinned words is [z^w] z(1+z)^(3L−1). Its unpinned exponential rate log(1+e^u)^3 has the same first two cumulants and quartic coefficient −1/64; its pinned amplitude at zero is likewise 1/2.

For completeness, write each coefficient as a circle integral at radius e^u, choosing u so the derivative of its logarithmic rate equals w/L. In both cases u=o(1) for the two regimes above. In the transfer case the other eigenvalue has strictly smaller modulus near the positive real saddle. Outside a fixed small angular neighborhood the spectral radius is also strictly smaller than the positive Perron value: equality in entrywise triangle inequalities would require the phases of the two diagonal loops, e^(iθ) and e^(2iθ), to be identical. In the neighborhood, Taylor-expand at the saddle; the Gaussian integral supplies (2πL times the second cumulant)^(-1/2), and all further terms give o(1) in the relative coefficient asymptotic. For the binomial rate the same argument uses |1+e^(u+iθ)|<1+e^u off θ=0. Both amplitudes and Gaussian prefactors have ratio tending to one.

For central weights the exponent difference is o(1), apart from L log(4/8)=−L log 2. For the moderate regime use u₀=(4/3)(w−3L/2)/L. Both saddle locations differ from u₀ by O(u₀³); inserting u₀ in either Legendre exponent changes it by O(Lu₀⁶)=o(1). The rate difference apart from −log 2 is −(3/16)u₀⁴+O(u₀⁶). Thus its total correction tends to −(3/16)(4c/3)^4=−16c⁴/27. Finally q/2^L→1, proving the stated ratios.

This isolates a cancellation between the leading two cumulants at a power-sized modulus. It does not say that prime-power radices, two marked radices together, or the actual prime-weighted pool have this mixing behavior.
