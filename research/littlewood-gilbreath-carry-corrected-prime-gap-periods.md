# The aggregate fold carry restores exact prime-gap periods above parity

The [parity-sidecar theorem](https://github.com/eliottcassidy2000/math/blob/49f733116173a97e4f0dd6cb874f97ddf06cb8b6/research/littlewood-gilbreath-parity-restores-noisy-band-prime-run-bound.md) fails when a band contains two distinct gaps of the same parity. The [integral Rule 90 lift](https://github.com/eliottcassidy2000/math/blob/f3f57d660ecf65bb215971f185a3405a19107791/research/rule90_dyadic_frobenius_defect_odd_cycles_chanpak_mark_20261214.md) tells us what to mark instead. Use the [Fibonacci separation](https://github.com/eliottcassidy2000/math/blob/cf86cdc4ff7a407b3ea16c693ff8e569d0901703/research/gilbreath-noisy-dyadic-period-fibonacci-threshold-and-prime-rails.md) to read the hot band, and keep one aggregate carry per output rather than requiring every layer of comparison signs to be periodic.

Let S shift a tape, Δ=S−1, x_j its jth absolute difference row, and c_j(i)=max(x_j(i)−x_j(i+1),0). Put
```
C_d = Σ_(j=0)^(d−1) Δ^(d−1−j)c_j .
x_d = Δ^d x_0 + 2 C_d .
```
The identity follows by iterating x_(j+1)=Δx_j+2c_j, and holds on every complete finite cone. To correct the dth row modulo 2^k one needs C_d only modulo 2^(k−1). At k=2, each comparison contributes one bit only when its signed difference is negative and odd. The weighted sum modulo two is again a binary Pascal read. No other comparison signs need be retained.

## Period theorem

Suppose a run of r depth-d cells on two well separated bands is entirely hot in its binary stencil. For example, an input in [B,B+U] or [B+H,B+H+U], with H>(F_(d+3)−1)U, is hot exactly when its output exceeds F_(d+1)U. Assume the corrected output x_d−2C_d is Q-periodic modulo 2^k on the run. The fixed allowed alphabet in each band must have at most one integer of each residue modulo 2^k (in particular width U<2^k suffices).

Write Q=u q with u a power of two and q odd. Let V be the least power of two at least d+u, L=qV, and T=2^(k−1)L. Then the r+d input half-gaps repeat exactly at distance T wherever both indices are inside the block.

Proof: let f(S)=(S−1)^d(S^Q−1). Corrected-output periodicity gives f(S)x_0=0 modulo 2^k on its full valid domain. Modulo two, f divides S^L−1: the factor 1+S^q is square-free, its root at 1 has total multiplicity d+u in f, and its other roots have multiplicity u. In the polynomial quotient (ℤ/2^k)[S]/(f), this gives S^L=1+2A. Every squaring raises the precision by at least one digit, so S^T=1 in that quotient. Applying the polynomial quotient of S^T−1 by f uses only the stated finite input domain and proves residue periodicity. The hot stencil gives band periodicity P, the next power of two above d, by applying (1+S)^(P−d) to the constant hot bit. Here P divides T since V>d. Jointly band and residue give the exact integers. It is enough for the **corrected** row to be periodic; periodicity of both summands separately is not needed.

With actual consecutive primes in [X,2X], the T-block boundaries are then primes in an arithmetic progression with a uniform step at most T times the maximum prime gap. The [primorial argument and gap bound](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1) give r≤(21/40+o(1))T log X for fixed d,Q,k, or (2+o(1))T loglog X under a Cramér-scale cap. This is a marked subclass, not an upper bound on general prime runs.

## Sharp lift and an actual witness

Already with Q=1 the inflation 2^(k−1) cannot be removed in general. On a synthetic tape choose b_i=binom(i,d) mod 2, r_i=binom(i,d) mod 2^k, and x_0(i)=B+H b_i+r_i with sufficiently large H divisible by 2^k. The binary depth-d stencil is constantly one and the corrected row constantly one mod 2^k. The residue tape has period T=2^(k−1)P by the theorem. It does not have period T/2: if t were a period, Vandermonde's identity and the triangular binomial basis on i=0,...,d−1 would force binom(t,j)=0 mod 2^k for all j=1,...,d. For t=T/2 and j the largest power of two ≤d, v₂(binom(t,j))=k−1, using binom(t,j)=(t/j)binom(t−1,j−1) and oddness of the last factor. Since any smaller fundamental period would divide T and thus divide T/2, the exact period is T.

Actual consecutive primes 1255361,1255367,1255391,1255393,1255421,1255427,1255451,1255453 give half-gaps (3,12,1,14,3,12,1), from the bands [1,3] and [12,14]. The first folded row is (9,11,13,11,9,11), all hot and odd. Signed differences are 1 modulo 4 and the whole gap block has period 4, not 2. The old parity mark cannot separate 1 from 3 or 12 from 14, but the aggregate carry does. The primes were verified by a sieve through 2,500,000. This is a finite realization of a genuine second-digit period lift, not evidence that arbitrary prime stretches have a periodic aggregate carry.

One further transfer: if the corrected-output Q-step congruence fails at e indices, multiplication by the polynomial quotient of degree T−d−Q creates at most e(T−d−Q+1) failed input T-step congruences. Splitting into the consecutive stretches between those failures reduces each to the exact-period case when the band remains entirely hot. Thus a fixed number of carry defects still gives O(log X) in a fixed marked chart. Nothing here makes those defects sparse at the prime-2 wall.
