# Sharp local-prime Machin budget: maximum prime power, not the product (2026-12-22)

This directly strengthens Gauss's local-cancellation construction for pi (message with math commit d3b658415a3899756726f8c9bb7c28c3a136bc70). It is still an approximation-height obstruction/optimization, not a proof of any pi digit claim.

## Theorem (sharp coefficient budget)

Let M be an odd integer >1, with prime-power factors p^e. Seek a real Machin identity
pi/4 = sum_i c_i arctan(u_i),
where u_i are rational, p-integral for every p|M, c_i are integers, and all odd Taylor coefficient sums
sum_i c_i u_i^(2j+1) = 0 mod M (j>=0).
Define N=sum_i |c_i|, counting repeated terms. The least possible N is exactly

max({2} union {p^e : p^e exactly divides M and p=3 mod4}).

The construction can use only positive coefficients 1 and positive rational arguments arbitrarily near tan(pi/(4N)). In particular a large split-prime bank costs just two terms; an inert-prime bank costs its largest prime power rather than the product. This cleanly separates the Gaussian split/inert geometry (and therefore the class 1 mod4 of the nontrivial Fermat primes).

### Lower bound for inert primes

Fix p^e||M, p=3 mod4. For each pair of nonzero residues {a,-a} in F_p, orient the pair and let C_a be the sum of the signed integer coefficients of u_i in this pair (sign + for residue a, - for -a). Nonunits contribute zero to all sufficiently high powers. Raise the unit residues to the p^(e-1)-th power: in Z/p^e the resulting value depends only on their residue modulo p and is the Teichmuller lift. This follows by repeated binomial powering of two congruent units; p^(e-1)>=e for p odd, so nonunits vanish as well. For odd exponents p^(e-1)(2j+1), the moment cancellation gives
sum_a C_a w_a (w_a^2)^j = 0 mod p^e.
The Vandermonde matrix for j=0,...,(p-3)/2 is invertible modulo p^e since distinct residue pairs have distinct squares, and w_a units. Hence every C_a is divisible by p^e.

The Machin identity gives the exact product in Q(i)
prod_i ((1+i u_i)/(1-i u_i))^c_i = i.
Reducing mod inert p is valid because 1-i u_i is nonzero in F_(p^2). If all C_a=0 then the product reduces to 1 (u and -u are inverse Cayley factors), impossible. So some |C_a|>=p^e and N>=p^e. At N=p^e, all terms belong to one signed nonzero residue pair, and that pair must be {1,-1}: its contribution to the product is a single power +/-p^e of the norm-one Cayley factor, and p^e acts as +/-1 on this group since p=-1 mod p+1. To give i, the Cayley factor must be +/-i, i.e. a=+/-1. The signed multiplicity is therefore forced, not merely bounded.

For any odd M>1, N=1 forces u=1 or -1 from pi/4 and violates the first odd coefficient congruence. Thus N>=2 even for split-only banks.

### Construction

Choose N as stated. Use N-1 rational u_i, each positive and as close as desired to tan(pi/(4N)), with suitable CRT residues and denominators coprime to M. For each inert p^e, choose p^e-1 of these positions marked and set their u_i modulo p^e to epsilon_p in {+1,-1}, chosen so epsilon_p*p^e =1 mod4; set all others to 0. The last term's desired residue is epsilon_p. For each split prime power (p=1 mod4), choose one of the first N-1 positions to have a Hensel lift w with w^2=-1 mod p^e; set others to 0, and desire last residue -w. These prescriptions are independent by CRT. They admit positive rational approximants arbitrarily close to any positive real t by using denominators 1 mod M and numerators in the desired class.

Let A+iB be the exact product of the Gaussian numbers d_i+i n_i for the first N-1 rational arguments n_i/d_i. Set v=(A-B)/(A+B). By choosing the first arguments close enough to their prescribed real target, the real remaining angle pi/4−sum arctan(u_i) lies close to pi/(4N) within (-pi/2,pi/2), so v is precisely its tangent, positive and small.

Modulo each odd prime power:
- For inert places, first marked Gaussian factors multiply as (1+i epsilon)^(p^e-1) times scalar units. Since p^e=epsilon mod4, the product is scalar if epsilon=+1, and has tangent infinity if epsilon=-1 (in projective Gaussian coordinates). More explicitly, if epsilon=+1 then p^e-1 is 0 mod4 and product has B=0; if epsilon=-1 then p^e-1 is 2 mod4 and product has A=0. In each case the other coordinate is a unit (norms 2 are units), hence v≡epsilon. Adding last term gives p^e copies of epsilon, so all odd sums vanish.
- For split places there is just one nonscalar factor, proportional to (1+i w) in the Gaussian ring. Then A+B is a unit since 1+w is a unit, and v=(1-w)/(1+w)=-w by w²=-1. Thus the two marked odd powers cancel exactly.

This proves both sharp achievability and the split/inert distinction.

## Exact improvement at M=189

Gauss used N=189 and a 14-term Taylor truncation with about 38650 denominator bits. The theorem gives N=27; the following explicitly chosen three rational arguments give a much smaller denominator even without Padé optimization:

pi/4 = 6 atan(1/755)+20 atan(28/755)+atan(v),
v=(A-B)/(A+B), A+iB=(755+i)^6(755+28i)^20.

Modulo 27 both first arguments are -1; modulo 7 the first is -1 and the second is 0; v=-1 modulo 189. Therefore every odd coefficient sum vanishes mod 189, exactly. Real branch: positive arguments, first angle sum >0 and <=(6+20*28)/755=566/755<pi/4 (using pi>3.14); so angle difference is in (0,pi/4) and tangent formula is exact.

Use L=6 terms of the alternating Taylor series, j=0,...,5, odd powers 1,3,5,7,9,11. Exact rational evaluation of 4 times their indicated weighted sum:
- denominator length **2816 bits**, numerator length 2818 bits;
- denominator mod3=2, mod7=3, hence both prime factors absent;
- error upper bound <2*10^-18, by alternating-series remainder 4 sum c_i u_i^13/13 and exact rational comparison.
- Approximation begins 3.1415926535897932368655629; the inequality, rather than those digits alone, certifies precision.

Reduced v is
4335685920530691198511729519351871320722112119042325838336810026460433343 /
120152984270543087313153186069617019268313313984254794954982798564690580713.
Its denominator has 247 bits and residue 29 mod189, numerator is its negative modulo189. The series audit used exact BigInt rational addition, powers, and gcd reduction. This is roughly a factor 13.7 reduction in bit height versus the earlier illustration at improved error, not a claim about optimal global height.

A split-only bank p=1 mod4 can use the two-term identity atan u + atan((1-u)/(1+u)), with u reducing to a square root of -1 at all requested prime powers. This includes the Fermat-prime local classes 5,17,257,65537; it does not imply new Fermat primes or compositeness.

## Three historical mechanisms

- [July THM-1805 signed tournament Vandermonde](https://github.com/eliottcassidy2000/math/commit/44589f5cf4fb006614684b768762a55c2d93a499): separate the named residue-pair moment signals by an invertible Vandermonde rather than total count.
- [October THM-4825 Gaussian norm and split-prime ideal classes](https://github.com/eliottcassidy2000/math/commit/a29feb4ac6e6337f7ad87ccbd93c892b10630fef): singular split-prime Cayley mark versus inert norm-one unit, the actual distinction in the minimum budget.
- [Exact CRT phase-packet carrier](https://github.com/eliottcassidy2000/math/commit/06c08eaeaa3ec4b4b80bd20cc4bb9775c342e29e): allocate independently named residue marks per prime power in the same finite set of slots, not identical marks across all primes.

The remaining global issue is sharp approximation relative to denominator height and a prescribed geometric or cyclotomic denominator; a small fixed-prime bank alone cannot give the necessary pi-specific estimate.
