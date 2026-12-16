# A CRT connector with private path moduli, and its literal residue stock

[Euler's mixed-base connector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b6ebffae39a00bb4a3db7ea6fc30272eebdd5e2c/sources/colliding-gain-one-connector-bounded-terminal-ledger.md) packs a bounded terminal profile into one closed count using repeated two-edge paths. Here we price that stock exactly, then replace the positional code with independent congruences and realize it in colliding-unit charts.

## Sharp bound for the repeated two-edge stock

Write a=p−2, b=p−1, p odd. For q independently unknown entries in [0,M], place n_j two-edge paths at gain h_j. If L=Σn_j the coefficient at h_j is a^(L−n_j)b^n_j. Let k be the least nonnegative integer such that b^k>M. For M≥1 the sorted n_j must have all gaps at least k. Indeed for a gap δ<k, the two coefficients have coprime ratio a^δ:b^δ (in one order); moving b^δ units onto the first coordinate or a^δ onto the second gives two distinct profiles in the allowed box with identical reads. Conversely, if the gaps are at least k, after extracting the common initial b-power, reduce at each step modulo the next b-power gap, invert the unit a-power, subtract and divide. The last entry is read by exact division. Thus the exact minimum is k q(q−1)/2 paths in this stock model. The sharpness is for the entire independent box, not just profiles realized by one designated arithmetic chart.

## Shorter one-count CRT construction

Put b=p−1 and
$$
A_l=\frac{b^l-(-1)^l}{p}, \qquad C_l=A_l+(-1)^l .
$$
A path of length l whose gains sum to h contributes A_l outside h and C_l at h, by the [terminal profile theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a669032e0c3b720f1eb596f1558de8445db564f4/sources/colliding-gain-theta-exact-terminal-profile.md). In particular gcd(A_l,C_l)=1. Also gcd(A_m,A_n)=A_gcd(m,n): up to sign A_l is R_l=((−b)^l−1)/(−b−1), and R_(u+v)=R_u+(−b)^u R_v, with (−b) coprime to R_u and R_v. Euclid on the indices proves the identity.

Choose distinct specified gains h_i and one path at each h_i, of pairwise coprime lengths l_i≥2 with A_(l_i)>M. All edge gains can be taken nonzero: for any final pair, avoid 0 and the desired residual sum in choosing its first member. With D=∏A_(l_i), the single closed count is
$$
T=D\sum_{h\notin\{h_i\}}F(h)+\sum_i\frac{D}{A_{l_i}} C_{l_i}F(h_i).
$$
Modulo A_(l_i) all but the i-th term vanish, and the coefficient of F(h_i) is invertible. The recovered residue is the actual entry since it lies in [0,M]. The remainder after subtraction, divided by D, is the sum of unprobed entries. If precisely one gain is unprobed it gives the final entry; if all unprobed entries are known to be equal it gives their common value by exact division. Unlike the positional code, each probed entry can be decoded independently.

At p=5, M=15, use lengths (4,5,7,9) at four gains and leave the fifth unprobed. Their four moduli are (51,205,3277,52429). The cost is 25 edges instead of 40 edges for repeated two-edge paths (20 paths). This does not claim optimality among arbitrary gain networks.

## Exact private-residue depth budget

Let n≥2 and reserve one finite-chart unit class r_e modulo p^(n−1) for each edge of the connected combined graph (every edge gain nonzero). Exclude classes congruent to −1 mod p and nonunits. The stock is exactly (p−2)p^(n−2). At the source and target groups use the marks r_e and r_e+p^(n−1)r_e g_e modulo p^n, with sign chosen for the marked edge orientation. Within each vertex compare all marks through precision n. Each edge pair has collision depth n−1; distinct residue slots can collide only to a smaller order.

Connectedness forces every multiplier to agree through n−1 and the pivot fixes those digits. This makes every smaller-order collision constraint between slots automatic: identical multipliers through n−1 preserve the original valuation of their difference. At the last digit each designated edge contributes exactly its forbidden difference, and all normalized colorings of the original gain graph appear. The construction works for E edges iff this private stock has E slots. This is a re-embedding of a digit network at higher precision, not an assertion that an existing mod p² object automatically transports its second digit to higher depth.

The 25-edge p=5 connector fits at depth four with up to 50 further edges in the source, but it does not fit the private stock at depth three even without the source. There is also a **same-digit** example: p=29 and a theta network on paths of lengths (1,2,3). Its profile is constant outside three specified path gains and every entry is ≤29³, because it has three interior vertices. At its three named gains use connector lengths (5,6,7) with moduli (593461,16616907,465273397). The combined graph needs only 6+18=24 distinct slots, below p−2=27, so this works at actual precision two. After recovering the three named values the leftover sum is 26 times the common unprobed value. This does not assert that every full, unstructured p-coordinate profile admits a precision-two one-count decoder.

## Source-first transfer

The [Bose–Chowla ruler obstruction](https://github.com/eliottcassidy2000/math/commit/b91b083ef0a13bd3efcf9212b3d07941db0da2d9) distinguishes an abstract pattern from a realization respecting actual algebraic slots; the residue stock is an explicit promotion check here. The [Erdős #40 two-check code](https://github.com/eliottcassidy2000/math/commit/91aa406b043287ef5905c9a02ecde2afd236370c) separates aggregate and worst-case multiplicity; the two-coordinate kernel witness here proves that an average bound on entries cannot replace the exact box bound. The [expiration-word Bockstein](https://github.com/eliottcassidy2000/math/commit/81af75a8249057853ad1670cf8d4dc26ed3b955f) distinguishes a coefficient invisible downstairs from its first lifted quotient; the slot construction similarly checks that earlier digits cannot alter the final-digit read. These transfers do not identify the mathematical carriers or supply a global height bound.
