# Signed Collatz rows, the 56/19 seam, and why a common escape radius fails

Inherits the [September mod-6 row synthesis](../collatz_mod6_20260917_synthesis.md), [October period-three bridge](../period3_graph_square_bridge_20261019.md), [paid first-exit obstruction](../collatz_paid_exit_127_20261012.md), [odd Euler product](../odd_euler_product_collatz_returns_20261204/README.md), and [marked size-four register](../eight_tilings_collatz_moore_planar_grammar_20261204/README.md).

## Exact row geometry

Define T_ε(x)=x/2 for even x and (3x+ε)/2 for odd x, with ε fixed in {+1,−1}. Negative 3x+1 is sign-conjugate to positive T_−. Split the integers into singleton Z_j={3j} and paired rows R_j=(3j+1,3j+2). On an odd start 2j+1, T_− lands in the left port and T_+ in the right port of **the very same row R_j**. Inverse even edges send the left port to the right port of R_(2j), and the right port to the left port of R_(2j+1); Z_j doubles to Z_(2j). The 0 mod 3 lane is dispensable only after the first odd update, at which point the sign sheet cannot return to it. For the fully accelerated odd-to-odd map, each extra halving flips the residue side modulo 3; with a=v₂(3x+ε), the output is ε(−1)^a mod 3. The simple left/right shift applies before those extra halvings.

Mod 12 is a four-row-index quotient. On either fixed sign, x and x+12 give shortcut outputs differing by 6 mod 12. Every fixed starting residue has two possible one-step endpoints modulo 12. Its two-step parity prefix is fixed, so the two-step affine map sends the four lifts x+12j (mod 48) to four distinct endpoints modulo 12: the increment in the output is 3^(r+1) mod 12, of additive order four. The six odd residues split 2+2+2 by mod 3; neither the sign selection nor the colour register should be inferred from the quotient alone.

## 19/8 is the exact common seam

For a consecutive odd run, writing u=x+ε gives u'=(3/2)u. Two odds give multiplier 9/4, three give 27/8. The displacement of the three-odd block is (19/8)u. For u=56/19 the two actual parity-respecting rational runs are
    plus:  (37,65,107,170)/19
    minus: (75,103,145,208)/19.
Both take three odd steps and advance by exactly 7. Their valuation budget v₂(u)=3 is exhausted precisely then. The separate 11-step plus cycle starting at 56/19 begins with three even steps; do not conflate these marked starts.

On the quadratic side, x²−29/16 cycles (−7/4,5/4,−1/4). In the coordinate y=(4x+1)/6 the map is (3y²−y−2)/2 and cycles (−1,1,0). The product of the three derivatives is 35/8=2+19/8, while the affine three-odd multiplier is 27/8=1+19/8. This is a shared difference, not a dynamical conjugacy. In particular the quadratic cycle is repelling but bounded.

Modulo 19, 2 has order 18 and 3=2^13. Modulo 361, 2 has order 342 (2^18=58 mod 361), and 3=2^139. Thus a multiplier 3^r/2^k equals 1 in these two rings exactly when k=13r mod 18 and k=139r mod 342 respectively. The three-odd block (k,r)=(3,3) passes at 19 only. The 56/19 rational cycle (k,r)=(11,5) passes both: 2^11−3^5=5·19². Its return fails mod 361 because its **translation** numerator has valuation one, not two. The fixed-minus integer cycle containing 17 has (k,r)=(11,7), its affine slope is 9 times that of the rational cycle, and its parity itinerary is not the same (nearest cyclic Hamming distance 4).

## Switching freely is a real obstruction, not a proof aid by itself

For every positive odd x, one sign makes 3x+ε divisible by four. The corresponding odd-to-odd output is at most (3x+1)/4 and is strictly smaller for x>1; this strategy reaches 1 from every positive start. The other sign gives valuation one, hence an odd-to-odd output at least (3x−1)/2. Choosing that sign forever gives growth of at least a factor 3/2 on x−1 at each step for x>1. This establishes opposite endpoints for the same start when signs can switch. It gives no outcome for either constant-sign trajectory.

A genuine mixed cycle is (7,11,17,25,37,56,28,14)→7, with word ++--+000. Its last three even steps from 56 have the same numerator ledger as the opening of the 56/19 rational cycle. The first odd edge at numerator 7 differs: the rational plus cycle goes to numerator (3·7+19)/2=20, while the integer mixed cycle goes 7→11. Exact signed return-word enumeration found no primitive mixed cycle shorter than 8 shortcut steps, and six up to rotation at length 8. To reproduce, enumerate words over {0,+,−}, form the affine numerator by multiplying b by 3 on each odd letter at position j and adding ε2^j, then test x=b/(2^k−3^r) for positive integrality, actual parity and distinct intermediate states. The integer four fixed-sheet cycles in the motivating catalogue are ordinary plus at 1 and minus odd-to-odd cycles (1), (5,7), (17,25,37,55,41,61,91); this does not claim completeness.

## A prospective fixed-sheet escape test, with explicit limits

For the quadratic, if |c|≤2 and |z|>2 then |z²+c|≥|z|²−2>|z|; comparison with r↦r²−2 gives genuine escape. Collatz has no such one-step outward or inward condition in real magnitude: fixed parity cylinders allow arbitrarily long increasing or decreasing initial segments from arbitrarily large starts. In particular an odd run of any specified length occurs at x=−ε mod an appropriate power of 2. The signed union also exhibits both outcomes by the adaptive choices above. These statements do not exclude all trajectory-dependent or noncompact escape diagnostics.

A cleaner unit retains the fixed sign and batches a maximal odd run and the following even run. Let x>1 be odd, a=v₂(x+ε), u=(x+ε)/2^a, e=v₂(3^a u−ε). The next odd start is y=(3^a u−ε)/2^e, and
    log(y/x)=a log 3−(a+e)log 2 + log(1+ε(1−(2/3)^a)/x).
The error is positive only on the plus sheet and negative on the minus sheet. For a hypothetical no-retreat segment all of whose odd starts are at least N>1, an accumulated multiplier log less than −b/N over b blocks forces a retreat on the plus sheet; a nonpositive one forces retreat on the minus sheet. Moreover for one block, put D=2^(a+e)−3^a. Then 2^e(y−x)=ε(2^e−1)−Du and Du≡−ε mod 2^e. Away from equality, whether that block rises or falls is exactly the sign of −D, despite the real additive correction. Summing blocks is the hard part. Proving an every-start crossing for either fixed-sheet accumulated score is not achieved here; [Tao's almost-all theorem](https://arxiv.org/abs/1909.03562) likewise is not an every-start result.
