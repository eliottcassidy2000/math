# Fixed Kummer parity repair costs two reads per tolerated layer

The [mixed-order gcd test](https://github.com/eliottcassidy2000/math/blob/3bd6cb640bab93426bff72ad9df50acb7495fee5/research/gilbreath-mixed-order-kummer-bank-parity-repair.md) optimizes auxiliary primes once the orders to be used are known. That differs from choosing a fixed auxiliary bank and then losing reads. Here is the exact obstruction and a sharp lower bound for the 2-primary repair, when no available read can recover the target by itself.

Work at top 2-adic depth e≥1, and reduce the selected top-order character rows modulo 2, writing row i as (a_i,b_i) with a_i its coefficient on 3 and b_i the nuisance coefficient vector. Assume no individual order allows parity row (1,0). We study recovery of the isolated target mod 2^e after up to f erased top-order reports; odd parts are not charged here. A necessary condition is parity recovery, and any parity certificate over F₂ can be implemented at e=1 directly. At general e the sharp construction below uses compatible lifts.

**Fixed-bank parity criterion.** Recovery after f erasures holds exactly when
```
min_y #{i : a_i + b_i·y = 1} ≥ f+1,
```
where y ranges over the nuisance space over F₂. Consequently any such bank needs at least 2(f+1) reads. Whenever two available top-order types can repair one another's missing bit, 2(f+1) is exact for recovery mod 2^e with reuse of the two order types at fresh auxiliary primes.

## Counting adversarial erasures

The target parity row is u=(1,0). If it is not in the span of the surviving rows, some binary vector x pairs to 1 with u and to 0 with every survivor. Such x are exactly (1,y). Thus the minimum number of erasures that can cause failure is the minimum Hamming weight of the evaluation vector (a_i+b_i·y)_i. This proves the criterion. At depth e, any recovery of the full target would have to recover this parity, because two exponent vectors differing by 2^(e−1)(1,y) have indistinguishable surviving top-order reports for such a witness, and differ in the target. Lower 2-adic orders cannot see this difference.

Average the weight over uniform y. Each row with b_i≠0 contributes exactly 1/2, while a row with b_i=0 has a_i=0 by assumption. The minimum is at most the average, at most half the bank size. This proves the lower bound even with unequal orders.

If two types repair the bit, the constructive parity proof of the gcd test chooses their lifted 2-primary character rows to sum, after known unit calibration, to (1,0) modulo 2^e. Choose f+1 disjoint copies of that pair using distinct auxiliary primes. At most f erasures leave a complete pair, and it supplies the full 2-primary coordinate. This matches the bound.

## An order-only test can pass every deletion and still be impossible to install

Take support {3,7,11,19} and orders 42, 66, 114. At their top valuation e=1 their respective only nontrivial quadratic relations are √21, √33, √57. Every pair has common gcd 6 and can be chosen to repair the target. Each read on its own is obstructed. With one erasure, the test 'every surviving pair of orders could be made to work' therefore passes. Nevertheless no fixed bank of these three reads works: the lower bound is four. Two realizable disjoint repair pairs (two auxiliaries per pair of order types) attain four. Which primes are selected must be decided before the erased report is known.

The connection to the singleton-verifier setting is literal: one evaluation vector names each possible indistinguishable rival, and a fixed experiment must cover all those supports f+1 times. It is a sensor theorem about wheel phases, not an estimate for actual prime runs.
