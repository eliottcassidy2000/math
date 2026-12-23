# Essential cube covers: two hyperforests and the K4 six-bit obstruction

## Source and scope
Read the complete mathematical TeX body of note 000218, [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/tex/intro.tex), [grow](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/tex/grow.tex), [two](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/tex/two.tex). I use its crowded-set lemma, which relies on the companion permanent theorem; I have not rerun Lean. The following transfers are standalone finite combinatorics.

## 1. All induced shores obey a two-forest budget

Let an essential cover of the real binary cube have m rows and n variables. A variable is a labelled hyperedge on the set of rows, incident to exactly the rows with a nonzero coefficient. For S a nonempty set of rows, let e(S) count variables whose *entire* incidence is in S.

**Theorem (conditional on the source crowded-set lemma).** For every nonempty S, e(S) <= 2|S|-2.

Proof. Put J equal to the complement of S. If J is empty, the source's global bound gives n <= 2m-2. Otherwise, essentiality gives a vertex avoiding every equation of J. Freeze precisely the variables touched by J at that vertex. On the remaining cube the equations of S cover, so by the crowded-set lemma a nonempty subfamily B of S touches at most 2|B|-2 of the unfrozen variables. Add B to J, reselect a vertex missing the enlarged J whenever it is still proper, and repeat until all m equations have been included. Every variable not originally touched is eventually included. If there were r blocks, the sum of their new-variable bounds is 2|S|-2r <= 2|S|-2. In fact this gives a strict saving of two per actual block. There is no need for J itself to be crowded.

Consequences:
* No variable belongs to only one equation, at any size. (Also follows directly by modifying its bit at a private witness.)
* The hypergraph has a partition into two hyperforests, each trimmable to an ordinary forest by choosing two incident rows per labelled variable. For any nonempty subfamily F of hyperedges supported on S, |F| <= 2(|S|-1); the hypergraphic matroid union characterization gives this claim, equivalently apply the partition theorem of Frank, Király and Kriesell (https://egres.elte.hu/www/tr-01-02.html). Explicitly the rank on a hyperedge subfamily is min over partitions P of m-|P| plus the number of crossing hyperedges. For any partition the internal edges satisfy |F_internal| <= 2(m-|P|); hence |F| <= 2 rank(F). Edmonds matroid union gives the two forests.
* At n=2m-2 every variable occurs in exactly one of two trimmable spanning hypertrees. The selected graph edges give two spanning trees on the m equations, with all variable identities preserved. This follows since each forest has at most m-1 edges.
* For any choice of two row tokens to remove from the duplicated-row ledger (possibly two from one row), all n variables can be matched into the remaining tokens. Indeed any variable subset F has row-neighborhood S; |F|<=2|S|-2 <= the remaining token count on S. Hall gives the assignment. At equality all surviving tokens are used. This is an incidence matching, not a nonzero permanent claim.

## 2. Two trees do not suffice: the six arcs of K4

Now insist the six binary variables are the edges of K4, the four equations are the vertices, and every equation uses precisely its three incident variables with nonzero real coefficients. K4 satisfies the two-forest law (partition edges into two spanning paths). Nonetheless **four such hyperplanes cannot cover the 64-state cube**. In fact at most 56 states can be covered; this bound is attained.

Local proof reduction: complement variables whose coefficients are negative. The solutions of a nonconstant linear equation with strictly positive coefficients form an antichain in the Boolean lattice. On three bits, after allowing arbitrary complements, the maximal sets of this kind are precisely the eight triples obtained by removing one point from a parity class and the four complementary pairs (Hamming distance 3). To see exhaustiveness, any antichain involving an endpoint is a singleton. Otherwise it consists of singleton and doubleton subsets; a singleton and doubleton can coexist only if they are complements, and they cannot coexist with a third point. An unmixed antichain extends to a full rank layer. Complementing coordinates gives exactly the stated twelve patterns. All twelve are real linear equation traces with all coefficients nonzero: the triples are signed weight-one/two layers, the pair is x_1=x_2+x_3 after arranging complementary solutions, and signs/flips vary. In the pair example the exact antipodal pair can be realized by 2x_1=x_2+x_3 (solutions 000 and 111), then complement any bits. Thus each maximal pattern is realizable.

For each vertex, lift its twelve local patterns to subsets of the 64 global boards. Exhausting 12^4=20736 choices gives maximum 56, and the exact histogram by covered cardinality is:
40:32, 44:192, 46:800, 47:256, 48:1792, 49:448, 50:4992, 52:6848, 53:768, 54:2880, 55:256, 56:1472.
The maximum by number of triple patterns (0,1,2,3,4) is 46,48,52,54,56. This is a finite exhaustive certificate, not an assumption about generic coefficients.

Independent analytic check for the all-triple case: incidence parities on K4 have even total, and every consistent parity word has eight edge assignments. If the four complementary desired parities are consistent, their fiber alone avoids the four triples. If inconsistent, flip exactly one vertex parity. For each of the four choices, fix that vertex's incident triple to its unique missing pattern; the remaining triangle's parity constraints leave exactly two assignments. Thus at least eight assignments escape in every all-triple bank.

Reproduce the whole finite check (Python, no dependencies):

```python
from itertools import combinations, product
E = list(combinations(range(4),2))
def signed_antichain(mask):
    for f in range(8):
        a = [i^f for i in range(8) if mask>>i&1]
        if all((x&y) not in (x,y) for x,y in combinations(a,2)):
            return True
    return False
P = [a for a in range(1,256) if signed_antichain(a)]
P = [a for a in P if not any(a!=b and a&b==a for b in P)]
assert len(P)==12
banks=[]
for v in range(4):
    ids=[i for i,e in enumerate(E) if v in e]
    banks.append([sum(1<<x for x in range(64)
                      if (p>>sum(((x>>i)&1)<<h for h,i in enumerate(ids)))&1)
                  for p in P])
hist={}
for a,b,c,d in product(*banks):
    k=(a|b|c|d).bit_count()
    hist[k]=hist.get(k,0)+1
assert max(hist)==56 and sum(hist.values())==12**4
assert hist=={40:32,44:192,46:800,47:256,48:1792,49:448,50:4992,52:6848,53:768,54:2880,55:256,56:1472}
```

The census was independently executed in JavaScript with BigInt masks. Note that the 56 here is an exact finite obstruction in the signed hyperplane class on all 64 labelled K4 arc assignments; it is not a Moore-graph cutoff.

## 3. Dictionary and forward question
A binary board can be interpreted as a labelled tournament, but the local hyperplanes are on marked incident edges, not arbitrary isomorphism classes. Two trees are the geometric support budget, actual comparison signs are the missing transport. Compare [converse integral eigenlattice](https://github.com/eliottcassidy2000/math/commit/767578a48e7c920009e4d66f8686eaae27489ca1), [Petersen seam matching layers](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90), and [shared-edge score collisions](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6). The doubled-tree variable pattern of the source achieves the bound, whereas the same edge/vertex budget concentrated on tetrahedral K4 does not. Next: classify two-tree support skeletons permitting essential extremizers, including parallel edge and hyperedge contractions. No conclusion about Gilbreath prime adjacency, cryptographic attacks, or an open conjecture is claimed.
