# Erdős–Straus: transposed Type II arms and a joint finite-bank obstruction

**Status:** an exact parametrization and a conditional obstruction to finite search banks for [Erdős #242](https://grandchallenge.ai/MATH-PROGRAMME/erdos/problems/0242/), which remains open. The finite census below is unconditional. The obstruction uses Dickson's conjecture.

Start from the [aligned divisor lanes and their frozen-factor obstruction](https://github.com/eliottcassidy2000/each-problem/blob/05d24a98dd6a57f71a52708015efc2775a382fa0/erdos-242/aligned-type-ii-factor-lanes-sieve-and-dickson-blind-core.md). Instead of fixing the aligned lane index, fix a primitive arm and its common multiplier, letting the lane go arbitrarily far. This sees genuinely nonaligned Type II representations. Nevertheless any fixed finite union of both kinds of search still has simultaneous blind primes under Dickson.

## Exact marked transpose

For p prime let x<y,z, p∤x, y=pu, z=pv, and write {u,v}={db,da} with gcd(a,b)=1. The equation x(a+b)=(4x−p)dab gives ab|x. Put x=t ab. Then t(a+b)=(4x−p)d and gcd(t,4x−p)=1 since p∤t. Hence d=t h, and

    hp=4htab−a−b.
    R=4hta−1 divides hp+a, and b=(hp+a)/R.

Conversely for fixed coprime positive a,h, take any positive divisor R≡−1 (mod 4ha) of hp+a. Recover t=(R+1)/(4ha), b=(hp+a)/R, and denominators x=tab and {y,z}={pht a,pht b}. If gcd(a,b)=1, p∤tab, a,b<hp and a≠b, this gives the required distinct Type II decomposition. For p sufficiently large relative to fixed a,h, gcd(a,b)|gcd(a,hp)=1, and t,b<p by R≥4ha−1. But **retain** the explicit check a≠b: equality forces a=b=1 and h|2, and for h=2 the diagonal can occur at primes p=4t−1. Prime-probe arguments that use only R below a small power of p also exclude b=a automatically by size. Uniqueness is up to interchanging a and b; unlike the aligned restriction, this parametrizes all Type II solutions.

There is one exact read redundancy: the arm (a,h)=(1,4s) tests divisors of 4sp+1 in class −1 mod 16s, so all its hits are already certified by aligned lane s, which tests the weaker modulus 4s. The decompositions need not coincide. This is duplication of the input-success test, not equality of the marked outputs.

## Joint obstruction (Dickson)

Fix finitely many aligned lanes s and primitive arms (a,h). Take a frozen set of primes containing those dividing 840, every prime up to the number of linear forms to be tested, and any prime dividing the forms' leading coefficients. Choose M supported on that set, divisible by 840, with exponent at each frozen q strictly greater than the valuation at p=1 of each respective positive form 4sp+1 and hp+a. On p=1+Mn each form has a fixed exact frozen part C dividing its value at 1. Include (a,h)=(1,1) if the companion filter is wanted. Assume Dickson and demand simultaneous primality of p and of all normalized residual forms U=(linear form)/C, after removing identical forms. Each is a unit at all frozen primes, while at unfrozen primes the number of forbidden roots is less than the size of the field. Distinct rows have distinct rational roots unless the original forms coincide: all the original forms are primitive, including an aligned row shared with arm (1,4s). Thus the system is admissible, and Dickson supplies infinitely many p. Take them large enough that U>C for every row.

For a lane, a complementary pair must touch the frozen part C|4s+1. No divisor of C is −1 mod 4s: the only candidate is 4s−1, which does not divide 4s+1. For an arm, set m=4ha. If R divides C it is at most h+a<m−1. Otherwise R contains U and its complement b divides C. From R≡−1 and p≡1 mod m (choose M divisible by all 4ha, by adding their prime factors to the frozen set), we get b≡−(h+a) mod m. For (a,h)≠(1,1), the least positive value m−h−a exceeds h+a≥C, because 2ha>h+a. For (1,1), C=2, and U=(p+1)/2≡1 mod 4 since 8|M; then the residues of all divisors of 2U are 1 or 2 mod 4. The companion also misses. This proves joint blindness against **all** divisors, including composite hits, with no bound on t inside an arm.

In particular, on the conditional blind sequence, any aligned certificate needs t beyond the selected bound. Any Type II certificate must also leave every selected box in the pair (min(a,b),h). This is not an obstruction to Type I or to Type II certificates escaping these windows.

## Exact bounded replay

Trial division over all 3,426 primes p≡1 (mod 840) through 10^7:
 
| Tests (each divisor inspected) | Misses |
|---|---:|
| Aligned t≤10 | 106 |
| Same plus (a,h)=(1,1) | 82 |
| Same plus a≤5,h=1 | 24 |
| Same plus a≤5,h≤5 | 0 |

Replay: for each prime, loop s=1,…,10 over positive divisors of 4sp+1 and test residue −1 mod 4s. For each arm loop h and a as indicated, reject gcd(a,h)>1, enumerate divisor pairs of hp+a up to its square root, and test each orientation R≡−1 mod 4ha and the four reconstruction checks above. For example p=499801 misses the first ten aligned lanes and all five aligned arms; (a,b,h,t)=(1,43461,2,3) gives denominators (130383,2998806,130331107566). Here R=23 is itself prime. The zero in the last census row is only a finite test; the theorem explains why extrapolating it to a finite-bank proof would be hazardous.

## Archive connection

The [Boolean subset inversion archive](https://github.com/eliottcassidy2000/math/blob/4e8d33c40f27c1a3fc0e876af352d705adb6796c/05-knowledge/results/category_mobius_speedups_S71o.out) separates labeled tests from their actual intersections. Here the label pair (a,h) and a marked lane can expose the same linear form. Before adding sieve dimensions, collisions must be normalized by rational root and their eligible-prime sets unioned; before applying Dickson, duplicate forms must be removed. The transpose itself retains an inverse only while R and the arm are marked.
