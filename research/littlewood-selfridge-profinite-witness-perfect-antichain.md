# A perfect antichain of profinite Selfridge witness supports

Extend [Kaczynski's infinite-clique extension](https://github.com/eliottcassidy2000/math/blob/3d8ac54433f167908d4748da9b9dc977cf4326b6/research/selfridge-witness-nerve-infinite-clique-profinite-address.md). Fix k>0 and write F(e)=k·2^e+1 at ordinary positive exponents. At a profinite exponent z, the congruence p^j|F(z) means the residue evaluation of e↦2^e modulo p^j using its finite period. Thus each such congruence is clopen; define the support W(z) as the odd prime divisors, allowing a priori an infinite valuation at each p.

**Result.** Every nonempty profinite exponent cylinder contains a closed copy of Cantor space on which:
1. every address has infinitely many distinct witness primes;
2. every prime has finite valuation at every address;
3. the supports of distinct addresses are incomparable under inclusion.

Consequently the failure of an integer lift is not a single exceptional address, nor does it require any infinite prime valuation. The cylinder can already impose any consistent finite collection of exact witness valuations. No independence of prescribed prime orders is assumed.

## Construct the two sides of the split

At a parent cylinder C choose an ordinary exponent a in C. Use the growth argument from the earlier note to find b in C and a prime p dividing F(b) but not F(a): freeze exact valuations at all primes dividing F(a) and at every earlier split prime to a finite common period, let F grow, and take a fresh divisor. Choose subcylinders C_a and C_b containing a and b, respectively, with p absent on C_a and its positive valuation constant on C_b.

Next start at a in C_a. Exclude all primes dividing F(b), together with all earlier split primes. The same growth argument gives c in C_a and a new prime q dividing F(c) but not F(b). Refine C_a about c to fix q at its positive valuation and refine C_b about b to fix q absent. The children now have opposite marked witnesses:
     
     left:  p absent,   q present;
     right: p present,  q absent.

All inherited constraints survive. Any extra finite forbidden list for *new* marks can be included in both growth arguments, regardless of whether an old valuation is zero or positive.

Iterate over the binary tree, never reusing split primes. At depth d also make all child moduli multiples of d!, and freeze the exact valuations of the first d odd primes by refining around each child's ordinary representative. Every branch has a unique address by the nested CRT conditions. The address map is continuous (deep agreement fixes each prescribed modulus), injective (siblings disjoint), and its image is compact, hence closed. Each branch carries a fresh positive witness at every depth, every local valuation is eventually frozen to a finite value, and the first place two branches diverge gives one prime exclusive to each of their supports. This proves the perfect antichain.

A complementary topological check: addresses with infinitely many witnesses form a dense G-delta. For each finite initial prime list, “some witness outside the list” is open and dense by growth in every cylinder. For each fixed p, “finite p-valuation” is open and dense because every ordinary exponent has this property. On the other hand finite supports are dense too, since positive integers meet every cylinder. Countable genericity is not a probability statement or a cover-minimality theorem.
