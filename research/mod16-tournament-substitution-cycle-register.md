# Recursive cycle register for Hamilton paths modulo 16

Let T=Q[G_i] be a nontrivial substitution of tournaments, with all fibers nonempty and at least two quotient vertices. Let H be the number of directed Hamilton paths and c the number of directed Hamilton cycles (cyclic rotations identified; c=0 below order 3). Put c_minus(A)=sum_v c(A-v). For each i write E_i(Q) for the number of unordered pairs of simple directed cycles through i whose supports intersect exactly in i and otherwise partition V(Q)-{i}.

## The two missing cycle reads

The exact formulas are
```
c(T) = c(Q) product_i H(G_i) + 2 sum_{|G_i|>=2} E_i(Q) mod 4,
c_minus(T) = c(Q) sum_{|G_i|>=2} |G_i|
             + sum_{|G_i|=1} c(Q-i) mod 2.
```
For a two-vertex quotient the last term for each deleted singleton must instead be c of the sole surviving fiber. The other terms stay the same. In particular c(T)=c(Q) mod 2. There is no appeal to a quotient orientation being transitive.

## Proof of the cycle lift

Project a spanning cycle to its cyclic maximal run word, with r_i occurrences of each quotient vertex i. For each word modulo rotation, the lift count is
```
product_i (r_i! P_{r_i}(G_i)) / d,
```
where P_r counts unordered spanning covers by r nonempty directed paths and d is the number of rotations fixing the quotient word. Indeed the runs in each fiber are assigned to distinguishable slots, and the d rotations act freely on actual assignments since vertices cannot repeat. The primitive word consists of quotient arcs and has at least three different symbols: a tournament has neither loops nor opposite arcs. If d>1, it divides every r_i and there are at least three such fibers. For odd d the factorial product has at least three factors of 2; for even d the valuation after division is at least 3 floor(d/2)−v2(d)≥2. Such words all vanish mod 4.

For d=1 the only remaining visit profiles are all once, or one repeated fiber of multiplicity two or three. All once gives the first term. For a sole thrice-visited i, the three disjoint rooted excursions can be cyclically arranged in two orders, so the quotient multiplicity gives an extra factor 2 on top of 3!. For a sole twice-visited i, the two excursions have just one cyclic order, counted by E_i. The factor 2P2 modulo 4 is zero for a singleton and two for every larger fiber: F(2)=2H+2P2, where F counts path covers with two labelled slots, and the odd-cycle cover expansion makes F(2) divisible by 4 for size at least two. H is odd by Rédei. This proves the first formula. For the second, delete one physical vertex. Either every quotient fiber survives and the parity is c(Q), or a singleton disappears and the parity is that of Q-i, with the stated one-fiber exception.

## Closure of the small input packet

For an s-site fiber write F(q) for the number of covers with q labelled slots, empty slots permitted. The odd-cycle-packing identity gives mod 16
```
F(q) = q^s H for odd q,
F(2) = 2^s + 4 [s odd] c + 8 [s even] c_minus,
F(4) = 4^s + 8 [s odd] c.
```
Indeed a pack of r odd cycles leaving u uncovered vertices has valuation 2r+u at q=2 and 3r+2u at q=4. For odd q, q^2=1 mod 8 and every nonempty pack has even weight. Since 6! vanishes mod 16, the ordered-cover compiler uses only F(0),...,F(5), recovering r!P_r by finite differences. The two new cycle formulas close recursion on size, H mod 16, and exactly the extra input types needed by those evaluations: c mod 4 on odd fibers, c_minus mod 2 on even fibers. When the two-vertex quotient exception involves an even output and a surviving single fiber, that surviving fiber is odd, so its c is already in the packet. This is a sufficiency result, not a minimality claim or an integer Hamilton extremum.

## Witness and replay

On a five-vertex quotient, lexicographic pair mask 10 (one bit denotes i→j for i<j) has c(Q)=1 and E_0(Q)=1. Replace vertex 0 by a transitive pair, leaving the other fibers singleton: the expanded tournament has exactly three Hamilton cycles, not one modulo four. A direct endpoint-mask cycle DP checked the mod-four formula on 950 seeded substitutions of expanded order at most 13, with 111 nonzero corrections. Literal one-deletion replay checked the near-spanning parity on the 456 even orders in that bank. The cycle DP fixes vertex 0 as the first vertex and adds a final arc back to it; it never divides by a cycle length.