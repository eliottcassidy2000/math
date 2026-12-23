# 031: Twisted tournament switch-lattice Smith law; the exact order-four exception

Scope: [000031-pke-from-near-linear-goldreich](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000031-pke-from-near-linear-goldreich) is cryptographic; manifest only inspected. Independent lattice geometry, extending [030](https://github.com/eliottcassidy2000/math/commit/962198c00716a581e7f3960f6cbcd6c1238aeb1d).

Let L=integer antisymmetric edge boards of K_n modulo vertex cut gauges. It is free of rank C(n-1,2). For a vertex permutation π with cycle lengths l_i, let O be number of unordered edge orbits, E number of even vertex cycles, o number of odd vertex cycles, and let Q count the following edge orbits:
* all edges within odd vertex cycles (sum floor(l_i/2));
* edges between two odd vertex cycles (sum gcd(l_i,l_j));
* one antipodal edge orbit in each vertex cycle divisible by 4.

Then coker(π+I) is free of rank f=O-Q-E plus torsion with B=Q-max(o-1,0) cyclic factors. All factors have order two except when every cycle length is divisible by 4, in which case precisely one factor has order four and the others order two. No odd torsion. Compare π-I, whose torsion is always elementary 2-abelian.

## Proof
A fixed class for -π means its twisted recurrence on edges is x_{πi,πj}=-x_{ij}+s_i-s_j for a named gauge s modulo constants. Close each unoriented edge orbit. When its closing equation has coefficient 2 (up to sign), it occurs exactly among the Q orbits above. Otherwise the coefficient is zero.

For each even vertex cycle let A_i=sum_j (-1)^j s_{π^j i} (choice of base point changes sign). For a cycle of length 2 modulo 4, the antipodal orbit closes with zero coefficient and forces A_i=0. For a cycle of length 0 modulo 4, its adjacent-edge orbit closes forcing 2A_i=0; antipodal closure has coefficient 2 and its right-hand side has parity A_i. Between two even cycles a,b, g=gcd(a,b), the zero-coefficient constraints are (b/g)A_i=±(a/g)A_j, each sign occurs among representative orbits as g is even. Between odd and even cycles the odd cycle's alternating contribution cancels; its partner is multiplied by an odd factor, forcing the even A_i=0. Between odd cycles the coefficient is 2 and its right-hand side has parity S_i+S_j, where S_i is ordinary gauge sum. The odd-within-cycle right side is always even.

Over m=2^a, a>=1, if an odd cycle occurs all even A_i vanish; otherwise choose minimum 2-adic valuation as in 029 and all A_i are determined by one. If a length is 2 mod4, that minimum has A=0; if all are divisible by 4, the minimum can be 0 or m/2, with the latter excluded at a=1 by the antipodal parity condition. When a>=2 both are allowed, because all resulting A_i are even and of order at most two. Thus an exceptional extra factor δ=2 arises iff all lengths divisible4 and a>=2.

The named gauge vectors modulo constants number m^(n-E-1)·2^(-max(o-1,0))·δ: one linear alternating-sum constraint per even cycle, common parity among odd sums, and quotient by all constants. For every such gauge the number of edge solutions is m^(O-Q)2^Q, with two roots for each coefficient-two equation. Divide by m^(n-1), the gauge class size, obtaining m^f 2^B δ. Over odd prime powers the same argument has A_i=0 (2 invertible), no parity constraints, and one root for each coefficient-two equation. Count m^f. These counts at all prime powers determine the Smith law.

## Finite independent verification
Constructed the action matrix in root-normalized coordinates and counted kernel sizes mod 2,4,8,16 by local elimination on all 506 partitions at n=2,...,14. Every count matches. Six cycle types in this range carry a genuine order-four factor: (4), (4,4), (8), (4,4,4), (4,8), (12). For one 4-cycle coker(π+I)=Z/4; for one 8-cycle it is Z^2⊕Z/4. Two 4-cycles give Z^4⊕Z/4⊕Z/2. The terminal order-four defect is global, not repeated per 4-cycle.

## Structural dictionary
This is the explicit fourth-torsion companion to the older Bott phase vs free gluing, the n=4 tetrahedron switch bank, and the twisted absolute-shtuka leg-register studies. The peer's four-to-five polar height pulse and folded odd-cycle charge law show distinct torsion mechanisms: here exactly one common dyadic bit survives twisting, whatever the number of divisible-four cycles. Neither classical absolute shtuka nor any cryptographic claim is established.
