# Native gcd reads versus rebuilding the full chord offset

For the [first chord row](https://github.com/eliottcassidy2000/math/blob/599da2c2f5e98ab1ccaa88630546b1a3324370a3/research/cauchy-first-chord-layer-chan-pak-totient-decoder.md) of odd parameter m and radius 2m−1, consider offsets 0≤j≤(m−3)/2, labeled gcd(m,j). Each report reads j² mod a chosen modulus and costs that modulus. Report slots may repeat and fail individually. Let b=2t+s for t wrong and s flagged-erased reports.

Let F=(log m)²/log log m, and let L be the sum of p^(2e−1) over all exact prime powers p^e dividing m. If the largest prime factor of m is m^o(1) and b=o(log m/log log m), the optimal fixed-bank cost is

    min{(b+1)L, 2F} + o(F).

If (b+1)L≤(2−δ)F for a fixed δ>0, the native branch is eventually exact. This is a decoder theorem, not coverage of new Hamiltonian-path counts.

## Actual row collision when a native factor is absent

A bank of cost at most (2−δ)F has LCM M≤m^(2−η) for some fixed η>0, by the [Landau asymptotic](https://arxiv.org/abs/0803.2160). Suppose its p-valuation a is less than 2e−1 for a native p^e. Write M=p^a C. Split the full prime-power factors of C greedily into A≤B≤sqrt(C S), where S is the bank cost: put each next prime power in the smaller bin, so the final ratio is at most the largest factor, at most S. Take h=p^ceil(a/2), u=(p+1)B, and v=t' A with 1≤t'≤p uniquely making u+v divisible by p. Since p is odd and p does not divide u, p does not divide u−v. Both offsets h(u±v) are positive and at most (2p+1)sqrt(pMS)=o(m), uniformly under the largest-prime assumption. Their squared difference is 4h²uv, divisible by M, but their truncated p-valuations differ since ceil(a/2)<e. Therefore omitting this native factor creates an actual collision inside the chord row.

## Faults and two constructions

Tolerating t errors and s erasures is equivalent to distance at least b+1 between any two report words of different labels, or equivalently separating all such pairs after any deletion of b slots. Below the Landau threshold the collision argument applies after every deletion. Thus each native p^(2e−1) must divide at least b+1 scheduled moduli. The sum of the native factors dividing one modulus is at most that modulus, since they are pairwise coprime integers at least two and their product divides it. Summing gives the native lower bound. Copies of the separate native prime powers attain it: the squared p-valuation truncated at 2e−1 determines gcd's exponent at p. The independent construction using the [fault-tolerant whole-offset bank](https://github.com/eliottcassidy2000/math/blob/238d652a86a5a4141a5c8e34336f3d98afa62242/research/chord-layer-square-read-bank-fault-tolerance-no-leading-cost.md) costs (2+o(1))F and supplies the other upper bound. For every fixed δ the collision gives the exact lower branch below (2−δ)F; letting δ decrease yields the asymptotic minimum formula.

For odd primorials the native cost is (1/2+o(1))F by the prime number theorem; the leading constants at b=0,1,2,3 are 1/2, 1, 3/2, 2. To vary the clean constant above 1/2 up to 2, square one prime near (β y²/log y)^(1/3) in the odd primorial through y; this adds (β+o(1))F in native charge. An exhaustive fixed-bank check gives m=105 optimum 15 with {3,5,7}, and m=315 optimum 34 with {8,3,5,7,11}, below the latter's native cost 39. For these fault-free checks replace each modulus by its prime-power factors and discard dominated lower powers, which cannot increase cost or change the LCM. Enumerate resulting banks up to the reported cost and test every offset pair via a residue-to-label dictionary.
