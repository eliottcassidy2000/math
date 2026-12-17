# The linked Pell fiber has an exact cheapest single modulus mark

The [mixed-prime-power component rule](https://github.com/eliottcassidy2000/math/blob/97bb92de552d1afa6179960a71bc9fe82013b2d8/research/ramanujan-collatz-mixed-prime-power-reflection-components-and-hidden-lifts.md) separates binary components from discarded high digits. An extra observation need not read the full exponent: the following gives the **smallest positive integer modulus D** for which reading e mod D identifies every exponent in a given nonempty fiber. This prices a single exact modulus read, not the bit cost of an arbitrary adaptive probe.

Let M be the lcm of all full clocks (and any required exact lane), and L the lcm of the effective address clocks. The joint fiber is the preimage under reduction mod L of the 2^c signed-graph solutions. It suffices to consider D|M: a mark on an exponent residue class modulo M is intrinsic only after replacement by gcd(D,M). For each rational prime q|M put b_q=v_q(L), a_q=v_q(M).

- If a_q>b_q, reading modulus q^a_q is mandatory. Otherwise two lifts differ only in the top q-primary coordinate and all other rows and reads stay fixed. Let H be the product of these mandatory prime powers.
- For any q with b_q>0, choose the effective row of maximal q-precision. Its projection is either constant across the reduced fiber or varies with **one** unpinned component. In the latter case let j_q be the first digit of disagreement: one plus the q-adic valuation of the difference of its two residue labels mod q^b_q. A modulus detects that component via q precisely when it contains at least q^j_q.
- Mark as covered every component detected by H. For each other component choose the smallest q^j_q among its detecting primes. The product of these chosen powers times H is the least D.

## Why the optimization separates

At any q, all q-primary coordinates in a joint solution are determined by the effective row at maximal precision. That row's labels either agree there or are controlled by one binary component. Thus one prime cannot detect two independent components, even if its clock contributes to many rows. Conversely every surviving component must change some CRT coordinate; otherwise flipping it would not change any row label and hence would not be a distinct graph solution.

If a mandatory high digit is missing, fixing all reduced coordinates and all other prime-primary directions gives two distinct full lifts that are indistinguishable modulo D. This establishes the first lower bound independently of the binary components. After including all mandatory primes, failure to read a given component leaves two reduced solutions that differ only in that component; lift them to agree wherever D reads higher digits. More explicitly all higher-digit primes already lie in H, and any component affecting their lower coordinates is already detected. Thus each uncovered component requires one of its detecting prime powers and no two components compete for one such prime. Reading the listed powers fixes all reduced coordinates and all remaining lift digits, proving sufficiency and minimality.

## Whole-bank example

For the [explicit alias at p=13121](https://github.com/eliottcassidy2000/math/blob/0dd2343d9ff6aef93cb093ab086a7c0daf2f31b6/research/collatz-pell-bank-global-reflection-aliases.md), the two alternatives 1604 and 5978 mod 6561 differ by 4374=2·3^7 and leave every other prime report fixed. The smallest modulus that can distinguish these two full exponent classes is therefore 3^8=6561: the entire disagreement is on that single 3-primary digit. Reading a smaller 3-power, or adding a prime-to-3 divisor of the common clock, does not help. The two alternatives still lie outside the distinguished e≡1 mod 3 width-84 lane.

This is an observation-cost result for exact Pell-square fibers. It neither makes local predicate successes independent, nor extends the inverse-length exclusion, nor proves Collatz descent.
