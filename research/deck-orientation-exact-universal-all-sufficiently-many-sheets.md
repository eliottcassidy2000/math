# The eventual deck period is already the exact scale law from 51 sheets on

Let p be the number of sheets in the abstract marked deck model. Let L_p be the least common multiple of the Smith exponents of binary simplex matrices of size at most p−1, as in the [exact individual-period spectrum](https://github.com/eliottcassidy2000/math/blob/7d08782b546ff0e9d9de8cc19bae34dacd056cac/research/deck-orientation-exact-forced-face-period-spectrum.md). **For every p≥51 the universal stock-lattice multipliers are exactly the positive multiples of L_p**, without discarding any early multiples. This extends the small-dimensional exact classifications without enumerating any large binary determinant table. The bound 51 is sufficient, not claimed optimal.

## A binary addition chain forces every q with logarithmically many sheets

Fix q≥2, and let ell=floor(log2 q). Start with one unknown x_1. Read the trailing ell bits of q by the usual binary recursion: double the current multiple of x_1 and, for bit one, add x_1. Implement a doubling by first making a *new copy* of the current variable, then adding the current variable and its copy. All additions therefore have distinct operand names, except that an addition of the original x_1 to the doubled value also uses different names. There are N≤1+3ell named variables x_i, including copies. Write the last as q x_1.

Introduce a complement y_i to every x_i. Use the following binary reading rows, with target one unless specified:
- x_i+y_i for i>1;
- the all-ones total on all 2N variables, with target N;
- x_j+y_i for a copy x_i=x_j, and x_j+x_k+y_i for each addition x_i=x_j+x_k;
- x_N, with target one.

The total recovers the omitted first complement row. There are 2N−1 relative coordinates before adding a guard bit. A physical row type is one column of this system: the columns are distinct. The retained complement rows distinguish variable pairs, every later x_i differs from its y_i in its own defining row, and x_1 is used by the first recursion step whereas y_1 has zero relative label. The equations force x_1=1/q, every later x_i is the prescribed positive integer multiple of x_1, and all y_i=1−x_i, so unit capacities hold. All variables are integral at scale h exactly when q divides h, since all are fractions with denominator dividing q and x_1 uses exactly q.

Put these rows in guard-zero. In guard-one, add the all-zero other word and every unit word on the other relative bits, including any padding, all with unit stock. Give the guard zero target. The guard-one differences and the guard-zero zero word ensure the signed stock lattice is full; positive packings cannot use the guard-one rows. This witnesses period q on p≤2N+1≤6ell+3 sheets, and on any larger number by padding. Consequently **every** q≤2^floor((p−3)/6) divides L_p. This uses repeated doubling with named copies, extending the earlier [Fibonacci carry chain](https://github.com/eliottcassidy2000/math/blob/06fe4482a3b66af2286dcfbce9a5352d72c50f84/research/deck-orientation-arbitrary-exact-scaling-denominator.md#zeckendorf-sized-denominators-with-a-fibonacci-carry-chain) from a sparse sequence of denominators to a full interval.

## Why the first multiple already clears every capacity

For completeness, the finite-quotient correction used in the [eight-sheet proof](https://github.com/eliottcassidy2000/abstract-structures/blob/3fec45098cde4d6adc3d1d345b54e00c22a2069b/abstract-concepts/deck-orientation-eight-sheet-sharp-2520.md) has a simple all-dimension cutoff. Let Delta_p denote the maximum absolute determinant of a full homogenized binary cube basis. Every multiple h of L_p with h≥Delta_p(Delta_p−1) works. Choose a fractional vertex. If fewer than p coordinates are fractional, project the independent fractional columns onto independent rows including the total row: its simplex exponent divides L_p, so there is nothing to repair. Otherwise the p fractional columns are a full basis B of determinant magnitude D. Every basic coordinate is at distance at least 1/D from either bound before scaling. All nonbasic coordinates are at integers at bounds.

Modulo B, use the available outside words with sign chosen *inward* from their bounds. Their classes generate the same subgroup as arbitrary signs (a finite group makes inverse powers available by repetition). The scaled margin's residue is in this subgroup by the named-lattice hypothesis. A shortest directed walk to it uses at most D−1 copies, because it repeats no state. Each outside word has at least h copies in its inward direction. Correct B by Cramer's rule: each coordinate changes by at most (D−1)Delta_p/D, paid by h/D slack. This proves the cutoff.

Now M=2^ell with ell=floor((p−3)/6). The central binomial coefficient binom(M,M/2) divides lcm(1,...,M): for each prime its valuation has at most one unit per prime power up to M, by the factorial floor formula. Therefore

    log2 L_p >= M−log2(M+1) > 2^ell−ell−1.

Hadamard's row norm bound on a signed p-by-p matrix gives Delta_p≤p^(p/2)/2^(p−1). It suffices that

    2^ell−ell−1 >= p log2 p − 2(p−1).

At p≥51, ell≥8 and p≤6ell+8. For ell=8 and 9 verify at the upper endpoints p=56 and 62 (the right side increases). For ell≥10, p≤2^ell so the right side is at most (6ell+8)ell, which is less than 2^ell−ell−1 by induction from ell=10. Hence L_p already exceeds the correction cutoff and every positive multiple succeeds. The forced-face witnesses from the Smith-spectrum theorem exclude every scale not divisible by L_p.
