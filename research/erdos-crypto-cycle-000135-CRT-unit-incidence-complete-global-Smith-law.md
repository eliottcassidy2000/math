# 000135 — CRT unit incidence and the exact cost of gluing a common tuple

Cycle 202/223. Independent arithmetic, building on 000134. The physical objects are unordered d-multisets of units modulo n whose sum is s, d≥3. Let H(n,d,s) be the free integer module on unit residues modulo n, modulo their multiplicity columns. This session classifies H for ALL n, not just prime powers.

## Rectangular gluing lemma
For each prime-power factor, consider the graph on its unit alphabet with an edge (a,a') iff the pair can coexist in an admissible d-tuple (loops allowed). All graphs are connected with a loop, except d=3 at 3|n,3|s, where there are precisely two complete looped components (units of residue 1 and 2). If 2|n and s≢d mod2 there are no columns at all. Indeed for d≥4 two or more odd-modulus unit fillers realize every sum; at a binary factor the filler sum has exactly the required parity. For d3 an odd local pair fails only at a+a'≡s mod p. At p≥5 any two vertices have a common neighbor by avoiding two residue classes among p−1; a loop exists. At p3 the mixed graph has cross edges and at least one loop, or exactly the pure two shores just described.

Group any factors into two blocks. Their cooccurrence graphs are direct graph products, not disjoint copies. Each product of connected graphs containing a loop is connected: move through a loop to extend a walk to any sufficiently large common length. For a pair of cooccurring letters in each block, place the letters in the first two tuple positions, and swap the second block only. Subtract the two column relations to get the rectangle
e_(a,b)+e_(a',b')−e_(a,b')−e_(a',b)=0.
Telescoping along paths proves all rectangle relations in each connected component. Iteration therefore writes each global generator as a single base plus the sum of independent local letter differences. In the exceptional split no tuple ever joins the components; apply the same argument on each shore separately.

Once rectangles are imposed, compare global columns differing in just ONE local tuple: exactly the local difference-of-tuples relations survive. Conversely these and a SINGLE remaining global d-tuple relation imply every global column, because arbitrary local tuples can be zipped. Thus the argument is a presentation isomorphism, not a rank inequality or a multiplication of already-quotiented local groups.

## Explicit answer
Every connected block has one free offset G. The local difference modules are as follows. At p≥5, with modulus q=p^e, take e_a=G+aD, qD=0, local target coefficient s. This follows directly: for a shift h and x,x+h units, compare x+h,y with x,y+h and complete the sum using a common filler. For d3 the only bad residue for y is s−x−h; the admissible y,y+h exclude at most two classes; a common intermediate y for any two x excludes at most four of p classes. For d≥4 completion always works. Hence the shift difference depends only on h. A triple x,x+h,x+h+k of units exists, so differences add. There are no further difference relations by the displayed model. At 2^e use the high digit x of 1+2x, order m=2^(e−1), target t=(s−d)/2. At 3^e use the exact 000134 high-digit proof: ordinary case has order 3^e and target s; exceptional mixed fixed j has order 3^(e−1), one additional free shore difference E and target (s−d−j)/3; pure split r=1,2 has order 3^(e−1), target (s−3r)/3 for that shore. These are difference relations, before setting the common tuple sum to zero.

Let M be the product of the local orders of D (coprime); t the CRT solution of local target coefficients. Replace sum of local slopes by one D of order M. The single global relation is dG+tD=0, except in the mixed exception where it is dG+jE+tD=0. Explicitly:
* Binary parity mismatch: H=Z^φ(n).
* Ordinary case: H=Z/g ⊕ Z/(dM/g), g=gcd(d,M,t).
* Mixed ternary exception: H=Z ⊕ Z/g ⊕ Z/(bM/g), b=gcd(d,j), g=gcd(b,M,t). This is d3, s≠0 mod3 (j=1 or2), or d4,s≡0 mod3 (j=2).
* Pure ternary split d3,3|s: take the direct sum of TWO ordinary answers with each shore's CRT target.
The Smith formulas follow from the first and second determinantal divisors of the two relations M D=0 and the global row. Trivial modulus factor M=1 works. At n=1 the single unit-class generator has order d.

Examples: (n,d,s)=(30,3,1) gives Z⊕Z/5; (30,3,3) gives Z/15⊕Z/15; (60,4,0) gives Z⊕Z/2⊕Z/10; (60,5,5) gives Z/5⊕Z/30. The 3→5 restoration is a real global phenomenon: the only free/multiple-shore exceptions are local ternary occupancy, although the finite torsion grows with all wheel factors.

## Historical roots
* [Complete divisor incidence envelope THM-4024](../01-canon/theorems/THM-4024-lrc14-complete-divisor-incidence-envelope.md): lower-divisor incidence preserves nested levels, while raw magnitudes can be discarded.
* [Plane six reframe parity](../04-computation/experiments/plane_six_reframes_parity_20261011b.py): boundary labels must persist through a gluing, rather than just a parity count.
* [Unit pack Frobenius gluing](./split-prime-density-gluing-preserving-unit-packs.md): unit survival is meaningful on a common object.
* Hadamard's Boolean versus integer rectangle gap supplies the peer contrast: here physical rectangle moves are actual integer relation differences. Neményi's common-shore marked lattice work likewise distinguishes projections from the full integral lattice.
This is a complete finite modular incidence classification, not a prime adjacency or Andrica proof.
