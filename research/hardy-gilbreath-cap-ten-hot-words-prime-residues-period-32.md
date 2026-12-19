# A finite-period filter for long hot cap-ten prime windows

This is a direct consequence, on the original **prime labels**, of [the cap-ten odd-pentagon cutoff](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md) and the [even-carry parity-death split](https://github.com/eliottcassidy2000/math/blob/f7d1313a224a8a0c09e465fd7824f8bd845123af/research/weil-gilbreath-cap-ten-apex-two-parity-death.md). It turns an internal-row bound into a test on named original prime residues. It does not settle the remaining periodic case.

Let p_0,…,p_n be consecutive primes starting above 19 with ordinary gaps at most ten, n≥32. If the normalized half-gap triangle has apex greater than one then

    p_(i+32) ≡ p_i (mod 4)    for every i+32≤n.

In particular one mismatched pair of prime residues at distance 32 in the list is enough to certify an apex at most one. The period is in prime *indices* inside the window, not a claim about prime values forming an arithmetic progression.

Indeed, the second row has cap 3; the odd apex 3 is ruled out for n≥32. If the apex is 2, write r for the first all-even parity row in the half-gap triangle, counting the original half-gaps as row zero. If r≤2 it is already ≤31. Otherwise the previous row is all odd, and as its heights are at most 3 it must contain a 3: a row of only ones would fold to all zero and stay zero. That 3 is the apex of an r-gap subwindow. Hence r≤31 by the odd-pentagon cutoff. Modulo two set u_i=(p_i−1)/2 and D=I+shift on bits. The half-gap bits are Du, so D^(r+1)u=0 on its entire defined row. Applying further binary differences shows D^32u=0. Since D^32=I+shift^32 in characteristic two, this is exactly the prime-residue condition above.

More generally if the recorded first death has depth r then p_i mod 4 is periodic within the window at stride 2^ceil(log₂(r+1)). When r+1 is not a power of two the actual restriction is stronger than periodicity: the permitted prime-residue words lie in the r+1-dimensional kernel of the order-(r+1) binary recurrence. Each initial r+1 bits determines the remainder; the recurrence is triangular because its outer coefficient is one. For n≥32 there are therefore at most 2^31 possible residue words among all windows which could still be hot. Counting those words does not bound how often actual primes can realize one.

Independent sieve replay through ten million (starts above 17) reproduced Weil’s maximum observed apex-two width 14, 4201 to 4289, and apex-three width 11, 21557 to 21617. This replay has no long hot instance and does not replace the proof of the filter. The next unresolved question is whether the actual cap-ten wheel and adjacency can force a mismatch or kill the surviving high-bit marks even when all these named prime residues match.
