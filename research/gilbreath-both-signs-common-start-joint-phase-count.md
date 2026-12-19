# Joint gap-and-start count for the two-sign Gilbreath wheel

The [common-start obstruction](https://github.com/eliottcassidy2000/math/blob/02edc63635b8bc3eae065eaf8a874c8746ee083d/research/riemann-gilbreath-both-signs-common-start-obstruction.md) counts starting phases for each fixed gap. The [earlier joint two-arm count](https://github.com/eliottcassidy2000/math/blob/161ea00f177e7bae4f3ddbcb6e4718ccf9ec4e0b/research/riemann-gilbreath-saturated-impulse-joint-wheel.md) counts joint gap and starting phases for one sign. Here the joint count for **both signs with the same start** is a triangular section, rather than the rectangular count for one sign.

For two arms of length L, odd prime L<p≤2L, and fixed impulse e nonzero mod p, put u=p−L. The exact number of allowed pairs (b,t) with nonzero ordinary half-gap b mod p and common start t mod p is

    J = Σ_(x=1)^u max(0, u−|p+2(x−u)−u−1|).

The zero gap adds p−3 pairs. The count J does not depend on the chosen nonzero e. In the regime p+1≥3u, it simplifies to R(R+1) with R=max(0,floor((4u−p)/2)).

To prove the formula, normalize the left arm to x,x+1,...,x+L−1. A starting residue avoiding zero must have x in I={1,...,u}. The two right starts are y₊,y₋ = x+L±e/b modulo p, both in I. Therefore their integer sum is congruent to 2(x−u), and between 2 and 2u. As 2u<p, the only possible representative is p+2(x−u). A sum of that parity is odd, so y₊≠y₋. Conversely an ordered pair y₊,y₋ of that sum specifies one nonzero z=(y₊−y₋)/2 and hence one nonzero b=e/z, and its normalized x specifies the original start. The triangular multiplicity for a sum s of two integers in I is max(0,u−|s−u−1|). If p+1≥3u all contributing sums are on the descending side of the triangle; their multiplicities are 2R,2R−2,...,2. At b=0 one merely avoids three starts from the distinct offsets 0,±e.

At L=8 the nonzero-gap contributions at p=11,13 are 0 and 10, respectively; including the zero gap they are 8 and 20. In contrast the one-sign joint count at p=13 is 25+11=36. A direct residue replay checked 1,524 combinations of (p,L,e) for odd primes through 31. These are local wheel counts only. In particular, the common start at all primes is obstructed by p=3 for impulses coprime to 3 and L≥3; the new count must not be interpreted as a common actual prime block.
