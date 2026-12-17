# Modulus four: exact fixed-bank cost at every distance

Let f(D) be the least number of fixed guarded reports modulo four that recover the abstract four-bit mask with pairwise report distance at least D, allowing repeated reports. The exact answer is **f(1)=4** and, for D=24q+r>=2 with 0<=r<24,
    f(D)=42q + b_r,
    b = [0,3,5,7,8,10,11,14,15,17,18,21,
         22,24,25,28,29,31,32,35,36,38,39,41].
Thus the cost recurrence f(D+24)=f(D)+42 holds already at **every D>=2**, but fails at D=1: f(25)=45, not 46. This is a cost recurrence, not a claim that every optimal bank contains the primitive block at all small distances.

The [exact integer replay](https://github.com/eliottcassidy2000/math/blob/c7dcb8275ebd0ec9e9df238652a2daae57da70ca/research/checks/mod-four-fixed-bank-all-distance-proof.py) verifies 25 upper banks and 49 lower exclusions using 391 explicit integer contradictions. It uses only Python's standard library. The preceding [multiple-four law](https://github.com/eliottcassidy2000/math/blob/d61f8a86e2ec9d4cfa2647a81c36a650e5a4e138/research/gilbreath-mod-four-exact-multiple-four-read-budgets.md) is included in the formula. [Weil's block-extraction cutoff](https://github.com/eliottcassidy2000/math/blob/bd9d6bd1562dc5d413641aa3133115d690cce7d1/research/weil-gilbreath-mod-four-block-extraction-cutoff-98.md) is the only input needed beyond the finite range and the earlier slope lower bound: every optimum at distance >=98 loses an optimal primitive block of length 42 and distance 24.

## Finite certificate

Upper bounds use explicit guard/address banks at distances 1 through 25. Add copies of the distance-24 bank as needed. The extra seed at 25 is essential for the improved residue-one cost.

For lower bounds below 98, the known slope 7/4 removes every length strictly below that slope; the multiple-four law handles its own residue class. The remaining 49 tests each rule out the length just below the claimed optimum. Padding by nonconstant queries extends any shorter bank to that length without losing distance. There are 20 undominated pair-separation vectors after deduplicating and promoting rows, as the replay computes from the complete palette. Conjugating by bit permutations preserves the menu and permits sorting the four singleton multiplicities. No mask symmetry is imposed beyond this harmless order.

The integer vectors x of multiplicities satisfy the pair-distance inequalities, the prescribed total-length equality and the singleton order. At an internal node of a certificate, split on x_j<=m versus x_j>=m+1. At each leaf the replay checks nonnegative integer coefficients whose linear combination of the available inequalities says 0<=a negative integer. Therefore each tree proves infeasibility over the integers. Floating-point optimization was used only to find witnesses, not to verify any of the exclusions or upper banks.

Apply the exact extraction result for D>=98 repeatedly. Since the displayed formula has period 24 after subtracting the linear part throughout the necessary finite range, it holds at every distance. No smaller positive eventual period is possible: achieving 7D/4 exactly occurs precisely at multiples of 24. This closes modulus four for the fixed guarded read model (D=2t+e+1 for t incorrect and e erased reports), not the arithmetic occurrence of masks on primes.
