# The normalized face reading excludes cubic gauges on all Fermat rungs, prime or composite

This strengthens [Euler's integral face theorem](euler-prime-power-gauge-obstruction-without-a-junta.md), which combined the Bier basis with a prime-power half-weight assumption. The key is to normalize the face reading before reducing it, precisely as in the earlier two-lattice normalized-trace principle.

Let m be any positive integer, p any prime dividing m, p^a exactly dividing m. On the middle slice of m-subsets of [2m], there is no integer-valued +/-1 function of real degree d orthogonal to constants and coordinate indicators if 2d<p^a. The integrality of the degree-d polynomial representative P is the same Bier-basis theorem used and cited by Euler ([Chandler–Sin–Xiang](https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/csx_hypercube-vm2v4a.pdf), section 3).

**Proof.** Fix a missing coordinate u. Let E_u be the normalized average over m-subsets omitting u. For a squarefree monomial x_B with u not in B and j=|B|, its average is
E_u x_B = binom(2m-1-j,m-j)/binom(2m-1,m) = (m)_j/(2m-1)_j.
Here (m)_j=m(m-1)...(m-j+1). For 1<=j<p^a, v_p(m-i)=v_p(i) for 1<=i<j, and v_p(2m-i)=v_p(i) for 1<=i<=j. Thus
v_p(E_u x_B)=a-v_p(j)>0.
A monomial containing u averages to zero; the constant average is 1. Consequently E_u maps every integral degree-<p^a polynomial into Z_p and its reduction equals evaluation on the formal empty pattern. Crucially this is true even when the raw number of face points is divisible by p: the ratio is computed first. It is not necessary that m itself be a prime power.

Since E_u f=0, this gives P(0)=0 mod p. Since E_u P²=1 and deg P²<=2d<p^a after squarefree reduction, it also gives P(0)²=1 mod p, contradiction. QED.

## Consequences

- For odd m, a pure cubic +/-1 gauge can only occur if all prime-power divisors of m are ≤6. Thus m divides 15. Among odd half-weights m>=3 the only remaining possible cubic rungs are 3,5,15. The first two are attained (Petersen and [Erdos's six-coordinate witness at m=5](erdos-ten-coordinate-cubic-boolean-gauge.md)); this leaves m=15, not every composite rung.
- At *every* Fermat-shaped half-weight m=2^(2^r)+1 with r>=2, each odd prime divisor q has ord_q(2)=2^(r+1), so q≡1 mod 2^(r+1). In particular q>=17 when r>=3; at r=2, m=17. Therefore q>6 for every r>=2. Hardy's dyadic parity ceiling allows only degree 1 or 3 at all these half-weights, even composite ones. Cubic is excluded by the normalized face theorem. The [coordinate spectral theorem](shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md) leaves exactly 2m coordinate gauges. This proves the gauge cutoff at Fermat-shaped m beyond 5 *without requiring primality*.
- This generalizes the [earlier influence-bound cutoff](shannon-fermat-rung-cubic-gauges-excluded-above-96.md) and the prime-power support floor. This is a local finite-gauge theorem, not a nonexistence proof for further Fermat primes. Its independence from primality is now an explicit part of the mathematical dictionary.
- For integer f with residue image annihilated by Q, the same proof applies if (deg Q)d<p^a and Q(0) is nonzero mod p. This is a reusable finite filtered-character argument linking the integral section and the local mod-p face, not a constructed absolute shtuka.

## Three prior techniques appearing at the same seam

The normalization is the abstract version of reading only the mixed direction missed by separate lattice reductions; an unnormalized sum can erase the decisive constant. The [cubic-density 27/125 comparison](shannon-27-125-central-cubic-three-five-density-contrast.md) likewise pays the exact power of p before comparing ranks and densities. The [Petersen gauge frame](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md) supplies the m=3 actual exception and distinguishes the register from a primality predicate.