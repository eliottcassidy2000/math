# Every finite continuous Collatz cutoff is the minimum of a rational cycle

Start the exact scalar coordinate at x=b>0. For a word w on E(x)=x/2 and O(x)=(3x+1)/2 let A_j x+B_j be its j-th prefix. Follow [Hardy's scalar rate criterion](./hardy-collatz-envelope-exact-scalar-rate.md): a strict survivor has x_j>b at every nonempty prefix. A word with a contracting prefix has a finite upper intercept cutoff
```
h(w)=min_(j:A_j<1) B_j/(1-A_j).
```
A word without any contracting prefix has cutoff infinity. We characterize all the **positive finite** cutoffs exactly.

## A fixed point makes a formal word 2-adically legal

Every prefix has form (3^o x+C)/2^j with C a nonnegative integer. If a prefix attains h>0, it fixes h=C/(2^j-3^o), a rational with odd denominator. Every earlier prefix of that word has value at least h, by the minimum definition and nonnegativity of B. On the odd-denominator rationals the parity map is well-defined: use the numerator modulo 2.

If a formal word of length j sends an odd-denominator rational to an odd-denominator rational, then **every prescribed bit was legal**. One way to see this is to stop at the first illegal bit: it produces a rational of negative 2-adic valuation. Both formal updates then strictly lower the valuation by one at every subsequent step, since 3 is odd and adding 1 cannot cancel a term of negative valuation. So legality cannot be repaired before the endpoint.

Applying this to the fixing prefix shows that h is the minimum of a genuine positive rational shortcut Collatz cycle. Conversely, read a cycle starting at its minimum h through one primitive period d. Its affine multiplier A is less than one (because it fixed h with B>0), its final prefix has cutoff h, and the previous prefixes have smaller or equal constraints only in the harmless direction: their cutoff is at least h. So its word realizes precisely that cutoff. The first all-even word has cutoff zero and is excluded.

Consequently the only possible **positive integer** cutoffs are 1 and the minima of any other positive integer Collatz cycles. This says nothing about unbounded orbits, and it is not a cycle-exclusion theorem.

## Exactly what equality adds

Let a_t(h) count length-t words whose scalar path lies strictly above h after every nonempty prefix. Let c_t(h) permit equality. If h is not a cycle minimum, the two counts agree. If h is a cycle minimum of primitive period d, every weak survivor that returns to h must begin with one or more full copies of its unique legal primitive cycle word. After its last return the remaining suffix is a strict survivor. Conversely any such concatenation is weakly surviving. This is a disjoint decomposition:
```
c_t(h)=sum_(0<=k<=floor(t/d)) a_(t-kd)(h).
```
The first-return proof uses only odd denominator and the legality lemma; the suffix need not be 2-adically legal. For h=1, d=2 and the returning word is OE. In probabilities each extra full loop costs 2^(-d). In particular strict and weak conventions at a *fixed* h have the same exponential rate, by the geometric bound or by the growth of a_t. This does not by itself prove left continuity of the rate as b varies.

This links the continuous intercept computation to the actual cycle question in a precise but limited way: **the breakpoints of all finite counts are cycles, while their weights also count formal nonreturning words.** The distinction is the same as in the marked first-hit work: an exact seam return can be recognized from endpoints because an illegal parity has irreversible 2-adic debt; nonreturning addresses still require their own argument.
