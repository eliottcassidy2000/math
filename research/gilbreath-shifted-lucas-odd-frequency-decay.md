# Odd-frequency Fourier decay for arbitrarily shifted Lucas XOR banks

Extend [Hadamard's sharp aligned all-odd-frequency mask exponent](https://github.com/eliottcassidy2000/math/blob/94469d3002c0ffe7755695f44261c9c7298b0b14/research/hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md) and the [all-dyadic influence budget](https://github.com/eliottcassidy2000/math/blob/4d1bf6408749160d89ef6a109374fea5a8545a1d/research/gilbreath-logarithmic-dyadic-influence-explicit-cap-gap.md). The aligned exponent does not automatically apply to intersections of different marked shifts. We prove a uniform stretched-exponential decay in binary depth for any fixed number of arbitrarily shifted masks, and hence the full odd-period minority mismatch bound. This is a deterministic certified-lane statement.

Fix a nontrivial odd-order root of unity ζ and R>=1. For h>=1 put L=2^h. Let f be an XOR of at most R shifted Lucas masks b_j(i)=binom(i-s_j,k_j) mod2, with unrestricted shifts and nonnegative integer mask indices (the parity word extends periodically to negative inputs). On every interval I of length L,

    |sum_(i∈I) f(i) ζ^i| <= C_(R,ζ) L exp(−c_(R,ζ) h/log(2+h)).

The constants need not be sharp. The same conclusion normalized by length holds on arbitrary windows tending to infinity.

## 1. The free-coordinate Fourier budget

On the h-bit board a subcube with arbitrary fixed/free digit positions has Fourier amplitude at most

    prod_(j=0)^(h−1) max(1,|1+ζ^(2^j)|) <= C_ζ L^α,

where α=average_j log₂ max(1,|1+ζ^(2^j)|) over the finite doubling orbit. Each factor is strictly less than 2 because ζ has odd order greater than one. Thus α<1 (and α=0 in the order-three case).

## 2. Intersections of arbitrary shifts: sparse or dense

After shifting I to [0,L), for one mask let c be the number of constrained positions below h. Its support in I is at most L2^-c, regardless of any higher constraints, because adding the fixed shift permutes the low residues once. Consequently if any mask in an intersection has c>=u, the entire intersection has Fourier amplitude at most L2^-u.

Otherwise at most R u low-bit constraints remain across the intersection. For each translated constraint at digit j<h, the allowed low j+1 residue set is a circular half-interval modulo 2^(j+1). Partition it into ordinary aligned dyadic intervals, at most 4(j+1)<=4h of them (cut the circular interval at zero, then greedily dyadically decompose each ordinary interval). Each such piece fixes a consecutive set of high-position bits **within the low j+1 coordinates**, without constraining higher bits. Its preimage on the full h-board is a subcube.

The high digits of each shifted address are constant on at most two intervals in [0,L), so all the high-bit tests together partition the board into at most R+1 ordinary intervals, keeping only those on which the high tests pass. Each ordinary interval has a disjoint dyadic decomposition of at most 2h pieces (allow a harmless additive constant for a full-board piece). These pieces are also subcubes. Intersect them with all the low-test cylinder partitions. Each nonempty intersection is again an aligned subcube, and the set is a disjoint union of at most

    (R+1)(2h+1)(4h)^(R u)

subcubes. Hence its Fourier amplitude is at most that number times C_ζ L^α.

Choose u=floor((1−α)h/(4R log₂(4h))) for sufficiently large h. The dense bound becomes exp(−c h/log h) times L, while the sparse bound is O_(R,ζ)(h L^((1+3α)/4)), strictly smaller than L by a fixed power. This is uniform in every shift, including those changing across high-bit boundaries.

## 3. XOR and periodic minority density

Expand the XOR indicator as [1−prod_j(1−2b_j)]/2. All nonconstant terms are intersection indicators already bounded above; there are at most 2^R with bounded coefficients. The constant term has bounded Fourier sum at ζ. This proves the claimed estimate on power-of-two windows. For general windows split into dyadic-length pieces; pieces of length below sqrt(L) have total length O(sqrt L), and the larger pieces retain the same stretched-exponential-in-log bound.

For any fixed odd p>1, apply this simultaneously at all nontrivial p-th roots. Finite Fourier inversion shows that over long windows the f=1 counts in each residue class are equal to the common mean density times L/p up to o(L), uniformly over all shifted banks of at most R masks. Let a fixed p-periodic word w have density d of ones and let δ be the empirical density of the bank f. Its disagreement fraction is therefore

    d + (1−2d)δ + o(1) >= min(d,1−d)+o(1).

Thus the minority-density mismatch floor now holds for **arbitrarily shifted** bounded XOR banks, not only common-origin intersections; it is sharp in the class because constants are available. In a cap-M surviving lane take R=M−2. This provides a quantitative obstruction to approximate, not just exact, nondyadic periodic templates. If the underlying period has a two-power factor, all nontrivial odd Fourier components still vanish on each fixed dyadic residue subsequence, by restricting the interval/cylinder argument to that residue and reindexing its higher bits. No step assumes the tape arises from primes.

The tradeoff is explicit: dense individual masks are cheap in total error; sparse shifted masks can be retained as finite cylinder intersections, so their odd-frequency risk has a power-saving budget. This is a literal mixed-origin comparison construction, not the claim that the aligned sharp exponent is preserved under shifts.
