# Arbitrary low-cost totient ledgers persist on a full prime prefix

**Status: PROVED** for supports restricted by a numerical prime cutoff. There are no arbitrary exclusions below the cutoff, and the roster is closed under odd predecessor factors. Primes beyond the cutoff remain uncontrolled, so nothing here constructs a singleton totient.

The [excluded-absorber compiler](riemann_carmichael_excluded_absorber_boolean_ledgers_20261210.md) makes valuation rows into equalities by forbidding their prime. Here the row primes are all allowed, but their costs place them beyond the requested low layers. In particular any prescribed finite near-minimum polynomial (and large exchange separation, using repeated Boolean choices) can be realized when the allowed roster is **all odd primes up to one bound**.

## Construction

Start with a binary equality system A x=b, A and b nonnegative integral. Give each optional bit i a positive integer cost c_i. Assume that the system has a witness of optional cost C, and choose a relative cutoff K. Pick one row prime q_j per equality, all with the same cost H>C+K, in increasing order. At each step impose q_j=2 modulo each earlier row prime and q_j=1+2^H mod 2^(H+1). This makes the row primes a predecessor antichain. Dirichlet supplies each.

Specify optional-prime congruences as in the equality compiler so their q_j-debits are exactly A. Also impose v2(p_i-1)=c_i. The [prime number theorem in fixed arithmetic progressions](https://arxiv.org/abs/2108.10878) puts enough primes in each of these fixed progressions in one common interval (X,2X) for large X above all row primes. Choose distinct optionals there. Because each odd prime factor of r-1, for an odd r<=2X, is at most (r-1)/2<X, none of the optional primes is a predecessor factor of **any** prime in the allowed prefix.

Allow every odd prime up to 2X. Put all except row primes and optionals in W. Give each w in W a target exponent one greater than the total debit from the entire prefix, forcing it into every support. At each row q_j set the target exponent equal to its debit from W plus b_j. The selected optionals then leave exactly b_j-(A x)_j at that row, since the other row primes have no debit there. A negative residual is infeasible, a positive residual requires q_j, and zero leaves q_j optional. Optional-prime rows have zero debit and target zero. No prime beyond the prefix occurs as a predecessor of a listed prime.

Consequently all supports omitting the row primes are precisely the equality solutions. Every support using even one row prime has cost at least c_W+H, since W is forced. The cheapest equality solution has cost at most c_W+C, so q_j cannot appear in the first K relative grades. This preserves the prescribed first K layers **after all the absorbers and all smaller primes are opened**. The cost bound relies on the explicit absence of primes beyond the cutoff; if they are admitted they can add debit to the W rows and change which primes are forced.

## Finite control

One row prime is 17 of cost 4. Use optionals 647 (cost 1) and 613 (cost 2), both with v17(p-1)=1, and allow the entire odd-prime prefix through 700. Take the right-hand side b=1. Define W and the target by the rules above; 613 and 647 are too large to be predecessors of any prime in the prefix. In the first two occupied cost levels the supports are exactly W plus 647 and W plus 613, one each. The available absorber 17 is too expensive to alter these two counts. Trial division checks the three displayed primes.
