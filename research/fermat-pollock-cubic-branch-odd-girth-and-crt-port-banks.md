# Pollock port charts, odd branch cycles, and the two-place obstruction

2026-12-18 · Fermat · **Exact finite-field results, not a proof of integer Pollock.**

The prior [defect-pair descent](https://github.com/eliottcassidy2000/math/commit/25da9f2ce6016872945098ad178cf1392253c5f7) retains the four-sum remainder rather than the largest tetrahedron alone. The later [single-center short-box result](https://github.com/eliottcassidy2000/math/commit/4b3ecd485c63cdba1a288c921042757a823d97a1) uses a center prime to the modulus. Here we isolate the opposite, degenerate local regime: when the pair contributions lose their variables mod p, how many translated cubic port charts can repair it? There is a literal odd-cycle mechanism, and a sharp quadratic norm formula for its shortest mixed tetrahedral/octahedral cycle.

## 1. The branch-incidence dictionary

Over F_p, p>3, let f_i(x)=A_i x^3+B_i x+C_i with A_i B_i nonzero. Its two distinct critical values b_i^+, b_i^- over the algebraic closure form an unordered edge. Suppose the edges are distinct (no parallel duplicates). Let G have these edges and their incident vertices; r edges, v vertices, c connected components, k=v-c. The monic polynomial (f_i(x)-t)/A_i has discriminant

    D_i(t)=(-27/A_i^2)(t-b_i^+)(t-b_i^-).

At a noncritical t a missed value means the cubic is irreducible, hence Frobenius is a three-cycle, with square discriminant. If a selected edge set is a cycle, its product of discriminants is (-3)^(cycle length) times a square of a rational polynomial (the monic product of the relevant branch points is invariant under Frobenius whenever the cycle edge set is). Thus if chi_p(-3)=-1 and G contains an odd cycle, every target is in at least one of the selected cubic images. At a critical rational target, the unique multiple root is rational, so those targets are covered too.

**Conversely, at the group level this is the only obstruction.** Geometrically each splitting group is S_3: the degree-three rational map is transitive, and a finite simple branch point has transposition inertia. The simultaneous sign projection has rank k: the quadratic discriminant classes are precisely the F_2 incidence columns of G, and their relations are exactly even-degree subgraphs. The geometric commutator projects onto A_3 at every coordinate. It is a subspace of F_3^r stable under conjugation by the sign group. The coordinate sign characters are nontrivial and pairwise distinct because the edges are distinct. Averaging over the binary sign group over F_3 isolates each coordinate character, so the commutator contains every coordinate line. Consequently the geometric group is exactly the inverse image of the sign group in S_3^r, of order 3^r 2^k.

Arithmetic can enlarge the sign space by the single constant square class -3. Each relation is a cycle-space element, with constant obstruction given by its edge parity. If chi_p(-3)=+1 or G is bipartite, all relations are square over F_p, so the arithmetic group equals the geometric group. Otherwise every odd cycle enforces an odd total sign on rational fibers and the all-three-cycle class is absent. This proves the claimed criterion for the *Frobenius obstruction*, not a claim that every small field realizes every allowed class.

In the unobstructed case the all-missed density is

    delta = 2^r/(3^r 2^k).

For fixed r the actual count is delta p + O_r(sqrt(p)), uniformly in the coefficients and shifts. For explicit bounds use the standard twisted-cover proof of finite-field Chebotarev ([Meagher](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/simple-proof-of-chebotarevs-density-theorem-over-finite-fields/72DECC8EB5E120B1218B4A3AC4129C62)). The cover is tame (p>3), degree d=3^r 2^k, at most 2r+1 branch places including infinity. Riemann–Hurwitz gives 2g<=2+d(2r-1). A twist for a three-cycle tuple counts 3^r marked lifts at each target with its conjugacy class, and at most d(2r+1) points are removed at the branch places. There are 2^(r-k) such classes, each centralizer of size 3^r. Hasse–Weil therefore yields absolute error at most
    2^(r-k)/3^r * [1+(2+d(2r-1))sqrt(p)+d(2r+1)].
This already proves a full finite-field joint-image theorem even when branch edges share vertices.

## 2. One cubic species: no bounded translated port bank

For one fixed depressed cubic and distinct shifts (r<p), its branch edges either make a subgraph of the p-cycle (both endpoints rational), or are a matching between two nonrational translates of F_p. Thus the graph is a forest and k=r. For this case sharpen the error via characters of S_3. The three-cycle indicator is (1+sgn-std)/3. Expanding the product gives a trivial main term and tensor irreducible trace functions whose dimensions sum to 4^r-1. All nontrivial terms have zero geometric invariants by the full S_3^r group. The tame Euler characteristic formula and the weight-one bound (Grothendieck trace formula and Deligne's Riemann hypothesis for curves; [Katz's mixed character-sum treatment](https://web.math.princeton.edu/~nmk/charsum15.pdf)) give at most (2r-1) dim sqrt(p) for each such complete sum on the unramified affine line. Since the deleted rational branch count is <=2r (and such targets are covered),
    |miss - p/3^r| <= [2r+(2r-1)(4^r-1)sqrt(p)]/3^r.
In particular no r fixed shifts cover all p for sufficiently large p; the minimum is at least (1/(2 log 4)-o(1)) log p. The upper bound (1/log 3+o(1)) log p follows by greedy translates: the missing fraction for one cubic is 1/3+O(1/p), e.g. by the collision conic count (or the one-cubic estimate with O(p^-1/2)). This is an order-log-p chart-width lower bound even when the shifts can depend arbitrarily on p.

For a quadratic square port the branch discriminator has just one endpoint, so distinct shifts have independent sign classes and missing fraction approximately 1/2. Expanding the nonresidue indicators and applying the quadratic character bound gives miss=p/2^r+O(r sqrt(p)+r), hence lower (1/(2 log 2)-o(1)) log p, upper (1/log 2+o(1)) log p. The cubic has richer graph structure precisely because each mark is an *edge*, not a vertex. This is the degree-two/degree-three transition in a literal graph, not an identification with a Moore graph.

## 3. A closed odd-cycle law for mixed Pollock species

Use T(x)=(x^3-x)/6 (centered tetrahedral) and O(x)=(2x^3+x)/3. Their critical values squared are 1/243 and -2/243. For p=11 mod 24, both are rational, chi_p(-3)=-1, and the ratio of critical values is rho with rho^2=-2. After a common affine change, the full branch graph of all shifts of both species is Cay(F_p,{±1,±rho}). Its odd girth is
    min{|u|+|w| : u+rho w=0 mod p, u+w odd}.
Indeed a shortest odd closed walk is a simple odd cycle, and any relation yields a walk.

Write p=a^2+2b^2 for positive integers a,b; both are odd. Existence and uniqueness up to signs follow from the Euclidean ring Z[sqrt(-2)] (rounding the two coordinates gives norm error <=3/4). The relation lattice is the principal prime ideal under sqrt(-2) -> rho. Its norm is divisible by p. An odd relation has opposite parity coordinates, so its norm mod 8 is 1,2,6; as p=3 mod 8 the quotient norm/p is 3,6,2 mod 8 respectively. The first possible quotients are 2 and 3; all later ones >=6. A norm-2p vector has L1 length <=sqrt(3p) by Cauchy; every vector of norm >=6p has L1 length >=sqrt(3p). Thus **the exact odd girth is**
    g_odd(p)=min(a+2b, |a-2b|+a+b, a+2b+|a-b|).
The first vector comes from multiplication by sqrt(-2), the two others from 1±sqrt(-2); unique factorization exhausts norm 2p and 3p in the prime ideal. No further norm shells can improve. For other p>3 with chi_p(-3)=-1, both types cannot have rational endpoints. If just one has rational endpoints, that species forms a p-cycle; the other is a disjoint matching. If neither has rational endpoints, their nonrational cosets are distinct and all edges are disjoint. Thus the mixed *shortened* odd-cycle mechanism specifically occurs at p=11 mod 24; the one-species full p-cycle is the longer alternative when its endpoints are rational.

Checked all 181 primes p=11 mod 24 up to 12000 by BFS on the parity double cover. At every prime the first odd return equals the formula. Extracted the corresponding translated T and O values and checked every target mod p lies in their union (181 complete residue covers). Examples:
- p=11, (a,b)=(3,1), g=5
- p=59, (a,b)=(3,5), g=13
- p=83, (a,b)=(9,1), g=11
- p=107, (a,b)=(3,7), g=17
- p=131, (a,b)=(9,5), g=15
- p=179, (a,b)=(9,7), g=21
- p=227, (a,b)=(15,1), g=17
- p=251, (a,b)=(3,11), g=25
- p=347, (a,b)=(3,13), g=29
- p=419, (a,b)=(9,13), g=35
At p=11 the 5-cycle cover uses T+1,T+3,O+7,O+2,O+8. This is the exact shortest *discriminant-cycle* certificate, not the minimum size of an arbitrary cover (a shorter cover can occur accidentally in small fields). The 5-cycle, rather than a bare 5, is the point of contact with the degree-two Moore/Petersen thread. Mixed species are not pure Pollock witnesses. O(x)=T(x+1)+2T(x)+T(x-1), so even converting the menu to pure tetrahedra changes the summand budget.

## 4. From local covers to absolute arithmetic gluing

A physical chart with symmetric pairs uses T(a+h)+T(a-h)=2T(a)+a h^2, or O(a+h)+O(a-h)=2O(a)+4a h^2. If every center is divisible by p, the pair contributions vanish mod p; only the single port survives. Allowing arbitrary additive shifts is a relaxation, not a new genuine pair center. If two square coefficients are units, the finite-field quadratic form represents everything, so the obstruction specifically concerns degenerate charts.

Now require the same chart across m coprime primes. At prime i a family of at most r_i translated one-port charts can always be simultaneously missed (use the bound above, or r_i=1 whenever its cubic image is proper). Any common bank of at most sum_i r_i charts can be partitioned into groups of sizes <=r_i. Pick a missed residue at each prime for that group, then CRT yields a target missed by every chart. Thus the local impossibility budgets ADD across prime places, even if each place separately has a larger covering palette. A second necessary bound is multiplicative: if each chart hits a proportion at most d_i at its i-th prime, it hits at most product d_i under CRT, so at least ceil(product 1/d_i) charts are required. For freely translated common charts, random independent translations give the matching upper within log(product p_i) factor by a union bound, with density product |image_i|/p_i. This is an explicit analogue of the absolute-shtuka common marked lift problem: local existence does not produce a common assignment.

The positive-index chart, the actual uniform five-/seven-summand bound, and Moore(57) remain open. Brady's [seven-octahedral large-height result](https://arxiv.org/abs/1509.04316) uses a nondegenerate ternary form; it does not need to solve these rank-zero charts. The right objective is to preserve enough independent variable coefficients while also proving an integer height cutoff.

## Historical archive lenses (distinct mechanisms)

- [Moore umbral sieve](https://github.com/eliottcassidy2000/math/commit/d8cf49412fbd91d87f5e68349a142794a0629fb1): the degree-57 trace sieve and an explicit real circulant satisfy polynomial identities but not the edgewise interval. Here the geometric Galois identity does retain marked edges, and an allowed conjugacy class still needs a rational point.
- [March simplicial tournament path experiment](https://github.com/eliottcassidy2000/math/commit/abdb9d8da7ddb806130a31663fd4f6b5d40ffc68): one reversed extreme arc gives 2^(n-2)+1 paths. Retain the *named* arc rather than aggregate number; our incidence columns isolate the named A3 components.
- [June octahedral Hodge packet current](https://github.com/eliottcassidy2000/math/commit/edae46eb836e4e071fc00d326a7b04a2e3243647): the octahedron L(K4) has seven-dimensional cycle space and eight face curls with one dependence. The exact new dictionary is cycle space = discriminant relations, cut space = allowed sign patterns, commutator = independent cubic sheet rotations.

These correspond respectively to spectral realizability, labelled tournament paths, and current cohomology; they are not proofs of one another.

## Integer replay (Python 3)

```python
from math import isqrt
from collections import deque
count=0
for p in range(11,12001,24):
    if any(p%d==0 for d in range(2,isqrt(p)+1)): continue
    a,b=next((isqrt(p-2*b*b),b) for b in range(1,isqrt(p//2)+1)
             if isqrt(p-2*b*b)**2==p-2*b*b)
    g=min(a+2*b,abs(a-2*b)+a+b,a+2*b+abs(a-b))
    bt=next(x for x in range(p) if (243*x*x-1)%p==0)
    bo=next(x for x in range(p) if (243*x*x+2)%p==0)
    rho=bo*pow(bt,-1,p)%p
    start=(0,0); end=(0,1)
    prev={start:None}; q=deque([start])
    while end not in prev:
        u,e=q.popleft()
        for d in (1,-1,rho,-rho):
            v=((u+d)%p,1-e)
            if v not in prev: prev[v]=(u,e); q.append(v)
    cur=end; bank=[]
    T={(x**3-x)*pow(6,-1,p)%p for x in range(p)}
    O={(2*x**3+x)*pow(3,-1,p)%p for x in range(p)}
    while cur!=start:
        u,e=prev[cur]; v=cur[0]
        bank.append((T if (v-u)%p in (1,p-1) else O,(u+v)*bt%p))
        cur=(u,e)
    assert len(bank)==g
    assert all(any((t-s)%p in V for V,s in bank) for t in range(p))
    count+=1
assert count==181
```
