# Collatz unit-start endpoint codebook: exactly two exceptional costs at every depth

This sharpens the unit-start version of [Shannon's cyclic min-plus endpoint reader](https://github.com/eliottcassidy2000/math/blob/d0c0f08caa3ea4b44e5e0e63b2ee8794daed6302/research/shannon-collatz-cyclic-minplus-endpoint-codebook-mean-capacity-signed-rails.md), complementary to [Weil's weighted ballot floor](https://github.com/eliottcassidy2000/math/blob/68ff948b44e623376e5806604bf9629ce7d6c6bb/research/weil-collatz-ballot-green-kernel-bounded-carry-weighted-quotient.md). The extra initial-unit digit is not a large uncontrolled cost. It has an exact two-exception geometry at all depths, on both signed rails.

For b=±1 let w_L(r) be the cheapest total valuation of a length-L word reaching residue r modulo m=3^L, with unrestricted initial ternary residue. Let v_L be the analogous cost modulo 3m with the initial residue required nonzero mod 3. Missing residues have infinity.

## Exact lift theorem

For every finite base cost w=w_L(r), the three named endpoint lifts r,r+m,r+2m have unit-start costs as a multiset
    {w,w,w+delta_L(r)},   delta_L(r) in {0,1,2}.
For every L>=1 EXACTLY TWO base residues have delta=2:
    A_L=-b mod 3^L, cheapest cost L,
    B_L=-b/2 mod 3^L, cheapest cost L+1.
Their unique cheapest words are respectively 1^L and 1^(L-1)2. For the plus rail these are the literal pair (3^L-1,(3^L-1)/2); for the minus rail they are its signed reflections. Every other base residue needs at most one extra halving for its previously missing unit-start lift, at every depth. This is an exact statement about individual inverse-chain residues, not simultaneous realization of a codebook by an orbit.

## Proof

For one cheapest word with total S, varying the initial residue mod3 sends its endpoint through the three lifts of the base r bijectively: the multiplier of the initial state is 3^L 2^-S. Thus at least two lifts already admit the same cost, by choosing the two unit initial residues. No lift can cost less than the base minimum. For the potentially missing lift, increase only the FIRST valuation by two, keeping every subsequent state fixed. If the old initial value was x divisible by3, the new inverse initial value is (4(3x+b)-b)/3=4x+b, a unit mod3. This proves delta<=2. It is valid as an actual inverse-chain transformation at positive odd endpoints as well as in the residue ring.

Now induct using the cyclic min-plus reader. On modulus m the last step has a parity sector a0 in {1,2} and chooses
    e(u)=min_(j>=0) [2j+w_L(T^j u)],   T(u)=4u+b.
Its output residue is (3u+b)/2^a0 mod3m, of cost a0+e(u). A lift u' modulo 3m maps bijectively to an output lift modulo 9m. The j-th choice uses the named predecessor lift T^j(u'). If any minimizing choice has parent residue outside {A_L,B_L}, then each lift can be filled with at most one extra halving by induction, so its child cannot be a delta=2 exception.

Observe that T(B_L)=A_L. A minimizing choice using parent A_L at j>=1 is impossible: the previous choice uses B_L and costs
    2(j-1)+(L+1) = 2j+L-1,
one less than the A_L choice. Thus A_L can occur in a minimizing choice only at j=0, u=A_L.

If a minimizing choice uses B_L at j>=0, its next choice uses A_L and costs exactly one more. It repairs the potentially missing unit-start lift, because the named bad lift of B_L maps under T into a GOOD lift of A_L. To check this physical statement, under the unique cheapest word 1^L and initial residue zero mod3, the bad lift is
    A_bad = -b + b*3^L/2^L   mod 3^(L+1).
The unique cheapest B word differs only in its last exponent, so B_bad=A_bad/2 at that same modulus. Then
    T(B_bad)-A_bad=A_bad+b=b*3^L/2^L,
which is nonzero modulo 3^(L+1) but zero modulo 3^L. Thus B_bad maps to one of the two good A lifts. Any other B lift already costs the base minimum. This proves that a B minimizer never produces a new delta=2 child, even if there are tied minimizing choices.

It remains to consider u=A_L and j=0. The minimum is L, and no j>=1 can come within one of it, because every positive length-L valuation word costs at least L. Thus the missing unit lift inherits the precise extra two from A_L. The two last-step sectors give exactly A_(L+1) and B_(L+1), whose cheapest words remain unique. The base L=1 consists of the two sectors with exponents1 and2 and both have missing-lift cost+2. This proves the induction on both rails.

## Consequences for the critical weighted codebook

For 0<t<1 put Z_L=sum_r t^w_L(r), Z^U_L=sum_R t^v_L(R), and
    theta_L = (sum_(r:delta_L(r)=0) t^w_L(r))/Z_L .
The exact relation is
    Z^U_L = (2+t) Z_L + (1-t) theta_L Z_L
              - (t-t^2)(t^L+t^(L+1)).
Hence the initial unit condition changes the aggregate weighted count by an explicitly bounded factor, and *every error of size two has been isolated* rather than hidden in a general O(1) repair budget. At the critical t=(beta-1)/beta, Weil's weighted floor makes the final term relative to Z exponentially small, O(sqrt(L)(1-t)^L). The remaining factor in [2+t,3] is exactly the weight fraction of residues where all three lifts are already cheapest. This gives no new proof of C_L(t)->0, and does not imply a growth improvement beyond constant normalization by itself.

Literal cyclic-minplus replay through depth11 for BOTH signs (354,292 finite base residues over the tested depths, with all three named lifts checked) gives the following representative histogram for delta=0,1,2 on either rail:
 L=1: (0,0,2)
 L=4: (0,52,2)
 L=5: (8,152,2)
 L=8: (552,3820,2)
 L=11: (20730,97366,2).
At depth11 the weighted fractions are respectively .01907027,.96349112,.01743861. These are finite diagnostics; no claim that theta converges is made. All delta=2 addresses match the explicit pair exactly.

## An arbitrary deeper unit/initial-residue bank

The same proof of first-letter repair gives a broader exact comparison without solving any further codebook. For a required starting residue subset S of Z/3^k, lift any finite base r modulo 3^L through all 3^k endpoints modulo 3^(L+k). A chosen cheapest word gives a bijection of endpoint lifts with initial residues x. Varying only its first valuation by 2j moves x under T^j, while preserving that physical endpoint and every intermediate after the first. Let d_T(x,S) be the forward cycle distance to S on this single cycle (T^j(x)-x has valuation v3(j) by LTE). The lifted cost is between the base w and w+2d_T(x,S), and exactly w for every x in S. Thus its total t-weight across lifts is at least t^w sum_x t^(2d_T(x,S)). For one prescribed residue this lower sum is exactly (1-t^(2*3^k))/(1-t^2), independent of the residue. For units it is 3^(k-1)(2+t^2). Alternative words can only improve these upper cost estimates; unlike the k=1 two-exception theorem we do not assert they are exact for arbitrary S.

## Three archived mechanisms

- [Ghost signed Collatz sheets and twin-prime rails](https://github.com/eliottcassidy2000/math/commit/dcf3a663a77a87f2a906b0a20b2ad37c42b6c237) gives the exact plus/minus reflection. Here it explains why the two exceptional residues exchange signs without changing their valuation prices.
- [One ternary lift exposes an invisible Collatz splice](https://github.com/eliottcassidy2000/math/commit/f229014a81f1daffc87d3f59fe2593ba9f936305) distinguishes physical admissibility at mod9 from a coarser clock budget. Our induction keeps the actual missing lift T(B_bad), not just its existence or its cost.
- [Nine-clock hidden ternary digit](https://github.com/eliottcassidy2000/math/commit/91c7f164921e30fe73bfcff5ac1eb03e7b507dbb) distinguishes existence of lifts from a coherent symmetry-preserving choice. Here the named bad lift is transported exactly across a cyclic successor, and a cost-one adjacent route repairs it on every nonexceptional branch.

This is a full-depth arithmetic codebook theorem, not a Collatz descent proof.
