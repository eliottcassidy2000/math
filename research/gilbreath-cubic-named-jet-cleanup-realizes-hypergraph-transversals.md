# Cubic named second-jet cleanup realizes arbitrary hitting sets

The [exact cubic Smith obstruction](https://github.com/eliottcassidy2000/math/blob/aef3dbc28df2a10365b0184f3cc5c879086fff39/research/gilbreath-three-center-cubic-cleanup-exact-smith-obstruction.md) leaves a cyclic quotient after adding at least one second jet. Cyclicity places no bound on how many **named** centers have to supply that jet: any finite hitting-set instance can occur, with one independently tracked prime for each unhit edge.

## Construction with no unintended primes

Let V be a finite vertex set, and let (E_i) be any nonempty list of subsets of V. Assign distinct odd primes p_i, and put P=∏p_i. Select distinct positive candidate centers a_v, avoiding 0,P,2P, with
```
a_v = 1 (mod p_i)  if v belongs to E_i,
a_v = 0 (mod p_i)  otherwise.
```
CRT gives a class modulo P for each v; add separate large multiples of P to keep the centers apart. Supply a first jet at every candidate and at the three extra centers 0,P,2P. These extra centers may themselves be nominated for second jets; they do not help hit any edge. For any nonempty set J of chosen second-jet centers, the remaining cubic quotient has exact order
```
product of p_i over E_i containing no v with a_v in J.
```
In particular hitting all edges is necessary and sufficient for an integer unit. With nonempty edges the minimum number of second-jet sites is the transversal number. Singleton edges force arbitrarily many named sites despite a cyclic quotient at each nonempty intermediate choice. Larger edges preserve any desired alternatives.

**Proof.** For b∈J the order is the gcd of binom(a−b,2) over all first centers a and j−b over j∈J. At odd prime p a binomial term vanishes iff a−b is 0 or 1 mod p. For an assigned p_i, the first centers are 0 or 1 mod p_i, and 0 is present. If any chosen center is 1, use it as b: the term from first center 0 is binom(−1,2)≡1. If every chosen center is 0, every term is divisible by p_i. In that case at least one of the terms from 0 or P has valuation exactly one, since their translated differences are both divisible by p_i and differ by P, which is squarefree. There is no unassigned odd prime in the quotient: the three extra centers 0,P,2P are pairwise distinct mod p for p∤P, and no translate of {0,1} contains all three. Likewise they are pairwise distinct mod 4, and binom(t,2) is even only for t≡0,1 mod 4. This excludes 2.

## Wide spacing, with an exact common factor

Multiply all centers by any positive D≡1 mod P with D odd. Then the quotient order is **D times** the same unhit-edge product. At p∣D, every center difference is divisible by p to valuation at least v_p(D), and the two translated differences from 0 and DP cannot both have any higher valuation since p∤P. The associated binomial valuations agree with the difference valuations. The assigned primes see the original residues and still occur exactly once when unhit, since DP has valuation one there. The other primes are ruled out by the three extra centers as before. Thus spacing can be made arbitrarily large without changing the incidence obstruction after the common factor D is removed. The argument concerns formal integral jets, not bounded repairs or availability of distinct signed sites.

## Replay with four overlapping clauses

Use primes 3,5,7,11 and vertex masks 1001,0011,0110,1100 (least significant bit charts prime 3). The first example is a four-cycle of clauses; either opposite pair of labeled vertices cleans it, neither singleton does. This replay checks every nonempty subset of the seven named sites, including second jets at the three ineffective extra sites, at both scales.
```python
from math import gcd, prod
p=[3,5,7,11]
P=prod(p)
m=[9,3,6,12]
A=[next(x for x in range(1,P) if all(x%q==(s>>i&1) for i,q in enumerate(p))) for s in m]
assert len(set(A))==4
A=[0,P,2*P]+A
for D in (1,2*P+1):
    c=[D*x for x in A]
    for s in range(1,128):
        J=[x for i,x in enumerate(c) if s>>i&1]
        b=J[0]
        g=gcd(*[(x-b)*(x-b-1)//2 for x in c],*[x-b for x in J])
        H=0
        for i,t in enumerate(m):
            if s>>(i+3)&1: H|=t
        assert g==D*prod(q for i,q in enumerate(p) if not (H>>i&1))
```

## Extension to every degree r≥3

At each center supply all jet orders 1 through r−2, and let the order-(r−1) jet be the named optional move. In coordinates of Newton grades 1,…,r a jet of order k at a has grade-j coefficient binom(a,j−k) for j≥k and zero otherwise. For b∈J, translating by −b presents the first r−1 standard coordinate columns at b; eliminating them leaves exact cyclic order
```
gcd( {binom(a−b,k): a in A, 2≤k≤r−1}, {j−b: j in J} ).
```
Choose all assigned primes larger than r. At an assigned prime, when every chosen center has residue 0 every translated first center is 0 or 1 modulo p, so all the additional binomial terms vanish. The degree-two term still caps the valuation at one, or rules it out when b has residue 1. The same three extra centers exclude unassigned primes by degree two alone. For spacing take D≡1 mod r!P. For each prime dividing D the factorial denominators through order r−1 are units, so every new binomial has at least v_p(D) while degree two still supplies a term of exactly that valuation. Thus the exact hypergraph realization and the factor D hold in every degree when **all the lower jet orders are supplied**. It makes no claim about using only first jets in higher degree.

## A second all-degree construction: only first and second jets

One can also realize the same arbitrary hitting sets in degree r using **only first jets and optional second jets**, with extra first-only centers. Choose all assigned primes p_i>r and use the same product P. Set the candidate centers to residue r−2 at p_i on E_i and residue 0 otherwise. Add first-only anchors with residues 1,…,r−2 modulo P, and two length-r arithmetic progressions of first-only centers, one beginning at 0 with stride PD, the other translated by a multiple of P and with stride P(D+1). Take D arbitrarily large and coprime to P. Translate the second progression, all individual anchors, and all candidates far apart while respecting their residues. Every two distinct centers can be farther apart than any specified spacing.

For first jets alone write V(c)=(1,c,binom(c,2),…,binom(c,r−1)). The determinant of r such columns at arithmetic progression centers with stride s is s^(r(r−1)/2): this follows from the ordinary Vandermonde and the product of the Newton-basis leading coefficients. The gcd of the two progression determinants is P^(r(r−1)/2), so no unassigned prime can divide the index. Now at p_i choose first columns at 0, PD, and one anchor in each of residues 1,…,r−2. Their determinant has p_i-valuation exactly one, since the only colliding pair is 0 and PD and all factorials are units at p_i. Thus the overall index is squarefree regardless of the choices of optional jets.

Modulo p_i the base columns span the r−1 distinct Vandermonde rows at residues 0,…,r−2, of rank exactly r−1. Pascal's identity says the optional second jet is V(c+1)−V(c). At a candidate of residue 0 it stays in the old span, while at residue r−2 it brings the missing r−1st residue, making rank r. Since the index was squarefree, it is again exactly the product of the unhit primes. In this construction the extra anchors really must be first-only; offering their second jets changes the hitting-set instance. This is the complement to the previous all-degree construction, where helper jets at the cleanup order can be offered but more lower-order moves are preinstalled.
