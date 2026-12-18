# Simultaneous base-four and base-eight cubic moments force only the 21-wheel

The [exact finite-wheel Prouhet construction](https://github.com/eliottcassidy2000/math/blob/39d7ecfa336e945fa372f45ccd0ebd03d1857085/research/littlewood-narcissistic-prouhet-exact-twin-wheel.md) fixes one radix histogram and its positional moments. Here is a simultaneous two-radix version, with no extra wheel obstruction from chunk alignment. For binary integers preserve **both** base-four and base-eight digit histograms, and all colored positional moments through order m in both radices. The unavoidable common divisor of the difference is
```
lcm(3^(m+1),7^(m+1)) = 21^(m+1).
```
For every odd modulus q, there is an explicitly generated single joint moment fiber containing a uniform family on the full coset modulo gcd(q,21^(m+1)) in Z/q. In particular the extra factor 3 introduced by switching on a common six-bit chunk grid (radix 64, whose predecessor is 63) is not forced by the actual two-radix readout.

## Necessity

For each base B and each digit c, the signed difference between two indicators at digit position j has zeroth through m-th moments zero. Its generating polynomial is therefore divisible by (z−1)^(m+1) over the integers. Multiply by the digit values, sum the polynomials and evaluate at B to get (B−1)^(m+1) | n−n′. Taking B=4,8 gives the claimed necessary divisor.

## Two simultaneously valid switches

Write V(z)=(1+z)(1−z³), the least common multiple of 1−z² and 1−z³ up to sign, with V(2)=−21. Choose two lists S,T each of length m+1, whose entries are odd, prime to 3, and coprime across the lists. Choose the first entry at least 3 and each later entry bigger than 4 times the sum of its predecessors plus 2. Distinct sufficiently large primes suffice, and for m=3 concrete lists are (5,31,157,809) and (7,37,191,997). Use the two jump polynomials
```
P(z)=∏_(s∈S) V(z^s),      Q(z)=∏_(t∈T) V(z^t).
```
Each V(z^s) has four coefficients ±1 supported at 0,s,3s,4s. Separation makes all product coefficients ±1 or zero and keeps every two sites in each full support at distance at least 3. Switch the 1s between the two signs, keeping 0 elsewhere in that window. Then no base-four or base-eight digit group can hold two marked bits. For a=2 or 3 the polynomial 1−z^a divides V(z^s): for a=2, −1 maps to −1 under the odd power, and for a=3 the root order divides 3s. Consequently both jumps are divisible by (1−z^a)^(m+1). Writing a jump as Σ_(r=0)^(a−1) z^r P_r(z^a), divisibility means that each P_r(Y) is divisible by (1−Y)^(m+1), since the residue decomposition is a free polynomial module. At residue r the occupied bit contributes the digit 2^r in base 2^a, with block-position coordinate (j−r)/a. Thus these are exactly the desired colored moment identities. The zero digit follows by subtraction from the fixed position set. Guard zeros separate different switch windows and a fixed leading digit makes the lengths in both radices common.

## No extra divisor

For odd s one has
```
V(2^s)/V(2) = [s]_8 [s]_(-2),     [s]_u = 1+u+⋯+u^(s−1).
```
If a prime divides a geometric sum [s]_u with u≡1, it divides s; otherwise u has order >1 dividing s (and u≡0 cannot contribute). Within either base u, cross-step coprimality excludes a common prime: the order or the prime would divide both steps. In the mixed-base case, if the prime is not 2 or 3, the multiplicative orders of 8=2³ and −2 have the same part prime to 6. Any nontrivial such order dividing each of s,t would therefore divide gcd(s,t). If either base is 1, the other has order dividing 6 and cannot contribute nontrivially on a step prime to 6; if both are 1 the prime would divide both steps. At 2 both geometric sums are 1; at 3 both bases have orders dividing 2, and steps prime to 6 give no hit. Thus
```
gcd(P(2),Q(2)) = 21^(m+1).
```

For q odd, place disjoint copies with shifts multiples of ord_q(2) (q=1 is immediate), so each copy of a given template has the same residue jump. Set g=gcd(q,21^(m+1)), r=q/g, and c=gcd(P(2)/g,r), where the integer division is valid. Independently flip the first i copies of P and first j copies of Q, for 0≤i<r/c and 0≤j<c. This produces **exactly r words**, one per residue of the reachable coset: the P jump generates the subgroup of size r/c, and the Q jump generates the quotient of size c because gcd(P(2)/g,Q(2)/g,r)=1. Only r/c−1+c−1≤r−1 copies are needed. An arbitrary fixed suffix fits after a guard and can be chosen so addition of two stays in that suffix, preserving the two-radix invariants of n+2 as well.

For the cubic test take q=3⁸. Six-bit aligned switches can leave all residues mod 3⁸ fixed, but this construction produces one word at each of the 81 reachable residues in its mod-81 coset. This is an exact family inside a joint moment fiber, not a uniform law on every word in the fiber or a prime-conditioned mixing estimate.
