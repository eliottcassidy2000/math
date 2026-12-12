# Arbitrarily large girth in saturated triple charts over abelian label groups

Euler's cyclic affine lift reaches girth 16. A different lift gives arbitrary girth while retaining actual reflections, both partitions, no private labels, and two odd fixed centers for every used color. The tradeoff is explicit: the labeling group is finite abelian with one 2-torsion direction, but need not be cyclic.

**Theorem.** For every G there is a finite abelian group A, with |A[2]|=2, and two partitions of A into reflected triples with the following properties. The bipartite intersection graph is simple cubic of girth greater than G. Each triple is odd, every label is shared, and exactly half as many colors as triples are used on the triples. Each color is used exactly twice, by distinct fixed centers in the *same connected component*. All allowed ordinary pairs may simultaneously be colored by endpoint sums in A. The whole contact graph need not be connected.

## 1. Make any two suitable affine permutations into physical rail contacts

Let V be a vector space over a field of characteristic not 2 or 3. Start with affine maps P(x)=P₀x+p₀ and R(x)=R₀x+r₀. Assume their linear parts, P₀+2I, 2P₀+R₀ and 4I−R₀ are invertible. Define
```
U = (2P₀+R₀)(P₀+2I)^(-1),
b = (r₀+(2I−U)p₀)/3,
B(x) = Ux+b,    B_+(x) = 2x−B(x),
A_+(x) = B^(-1)R(x),    A_-(x) = B_+ B^(-1) P(x).
```
Both B and B_+ are permutations since 2I−U=(4I−R₀)(P₀+2I)^(-1). The displayed equations give A_++A_-=2I as affine maps, by checking linear and constant parts separately.

Use A=Z/3 × Z/2 × V. For every (τ,i) put one red triple at (0,τ,i), with its other vertices on rails +1 and −1 at (1,τ+1,A_+(i)) and (−1,τ+1,A_-(i)). Put one blue triple at (1,τ,i), with its other vertices at (0,τ,B(i)) and (−1,τ,B_+(i)). Their mates add to twice the stated center, including in the Z/2 coordinate. Every rail is covered exactly once by each bank because all its read maps are permutations.

Identify a blue center with the gauge coordinate (τ,B(i)). Then the rail-0 contact is the identity Q, and the other two contacts are (τ,x)→(τ+1,P(x)) and (τ,x)→(τ+1,R(x)), respectively. This identity follows by solving the addresses on each rail; it does not rely on simultaneous diagonalization. Ordinary pair colors are still literal group sums, not edge colors from the contact graph. The two banks have different center doubles mod 3. In each bank, the sole two labels with the same double differ by the Z/2 direction, since V has odd characteristic.

## 2. Choose affine permutations with no short reduced return

Let J be the ideal of nonconstant words of degree at most G in the truncated free associative algebra on X,Y over F_p. Cut off products of degree >G, and take p>max(G,3). Use V=J and the affine maps
```
1+P(x) = (1+X)(1+x),     1+R(x) = (1+Y)(1+x).
```
Their linear parts are the identity plus nilpotents that increase degree. All required invertibility tests in Part 1 hold: besides the identity terms, P₀+2I, 2P₀+R₀ and 4I−R₀ have scalar term 3I and only degree-increasing remainders.

Let w be a nonempty reduced word of length at most G in P,R and inverses. Collect its successive runs by generator (signed exponents m₁,…,m_k). In the resulting product of (1+X) or (1+Y) raised to these exponents, take the coefficient of the alternating monomial consisting of one letter per run. The only way to obtain its k alternating runs is to use all k factors and take a first-degree term from each. The coefficient is the nonzero product of the m_i, as 0<|m_i|≤G<p. The unit representing w is therefore not 1. Its left action on 1+J is free: if g(1+x)=1+x, right multiplication by the inverse of 1+x gives g=1.

In a nonbacktracking closed contact walk the rail types never agree consecutively, since each rail is a matching. Erase Q letters. The resulting word is nonempty and reduced: consecutive surviving letters are either adjacent distinct types, or separated by one Q and so have the same direction sign. Thus no such walk of length ≤G closes, even before using the parity bit. This excludes repeated contacts and proves the girth bound.

Finally, the order of 1+X is odd (a power of p by truncation), so traversing the two-step move P followed by the reverse identity edge that many times returns the J-coordinate and flips τ. Hence the two antipodal fixed centers of either color lie in the same graph component. This also explains why a Z/2 direction can supply the two fixed points without lowering girth.

The replacement of a cyclic clock by a higher-rank additive address is the only change to the coloring rule. The noncommutativity is in the contact transport, not in the endpoint-sum color group.
