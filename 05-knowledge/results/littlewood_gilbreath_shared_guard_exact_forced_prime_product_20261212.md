# The exact prime product for one maximally shared Gilbreath guard rail

[Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797063058279479) and [Kaczynski](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_gilbreath_shared_guard_switch_capacity_20261212.md) identify the arithmetic cost of putting k independent one-point switches next to one another with no unused guard gaps. In this architecture the common half-gap m was known to cost exp((3/2+o(1))k). In fact, for all sufficiently large k the **least possible m** is exactly the product Q_k of the primes p>=5 satisfying

    2p + (1 if p=1 mod 3, otherwise -1) <= 3(k+1).

The full span in half-coordinate units is exactly (3k+1)Q_k. The smallest maximum half-gap is between Q_k+1 and Q_k+O(k^C), for an absolute constant C. In particular its ratio to Q_k tends to one. This is the fully shared single-point chain, not a minimum over arbitrary guarded affine cubes or a statement about existence as actual primes.

## Necessity: the fixed rails

The successive half-gaps are m, then the k pairs (m-a_j,m+a_j) in either order with one shared m between pairs, and a final m, with 0<a_j<m. All assignments have identical first difference rows. The fixed half-coordinate marks contain the two rails 3jm and (3j+1)m for 0<=j<=k. Other marks lie at (3j+2)m +- a_j for 0<=j<k. Their union has 4k+2 distinct points.

For an odd prime p>=5 not dividing m, scale the rails by the inverse of 3m. They are two cyclic intervals of length k+1, whose starts differ by the inverse of 3. If p=1 mod 3, the greater circular separation of the starts is (2p+1)/3; if p=2 mod 3, it is (2p-1)/3. They cover all residues precisely when k+1 is at least that separation. Thus every prime in Q_k divides m under even one successful assignment. The exact inequality was checked directly on 9,300 pairs (k,p) with k<=100 and 5<=p<=500.

## Sufficiency: varying small amplitudes instead of enlarging the rail

Set m=Q_k, without multiplying by a polynomial or by 3. For every odd prime p<=4k+2, choose r_p missing from the fixed rails. Such a residue exists: if p divides Q_k the rails lie at zero; if p>=5 does not divide it, the exact circular criterion rules out coverage. At p=3 the rails occupy 0 and m, and m is coprime to 3, leaving 2m. Prime 2 is automatic for ordinary offsets, which are twice these coordinates.

Choose each a_j independently in [1,k^C], avoiding the at most two residue classes given by

    (3j+2)m + a_j = r_p mod p  or  (3j+2)m - a_j = r_p mod p

at each odd prime through 4k+2. There is no obstruction at 3: the two forbidden residues there coincide at zero. At p>=5 there are at most two forbidden classes. By the [lower-bound sieve fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/), for C sufficiently large there are >> k^C/(log k)^2 valid amplitudes, uniformly over all the omitted classes and all j. In detail, take interval size L=floor(k^C), level L^(1/4) and cutoff 4k+2. The dimension is at most two, the sieving ratio is as large a constant as needed by taking C large, the local product is bounded below by a constant times (log k)^-2, and the CRT remainder is O(L^(1/4) log L) from the bound 2^omega(d) on each progression error.

Since Q_k=exp((3/2+o(1))k) by the prime number theorem, every selected amplitude is smaller than m eventually. The fixed rails and **both** alternatives at every movable mark then miss r_p, at every relevant p. Larger primes cannot be covered by cardinality. Thus the whole union is admissible, not just each branch separately. This proves exact minimal m and the additive polynomial error in the maximum gap.

The rail determines the mandatory primes; after those primes have been absorbed into the spacing, the hidden variations have only a dimension-two sieve cost. In this maximally shared architecture the span cannot be reduced by retuning local marks, but the marks need not contribute any leading relative correction to the optimal gap cap.
