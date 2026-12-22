# Deficit 30 k58 two-deficit-two inventory: exceptional singleton pair closes the matching branch

2026-12-22. **Exact completion of the k=58 residual** using the preceding high-owner exclusion, matching proof, and test bank of at least 1864 doubly-good pure-unit sites J. See [matching and palette lemma](https://github.com/eliottcassidy2000/math/blob/9c2befcd2dbc6066fc1240bb9fcd218021dc311d/research/gauss-moore57-deficit30-two-weight-two-matching-and-pure-unit-palette.md). The new argument needs no further omitted-unit common-label bound. Combined with the existing (3,1,...) closure and no-hole repair, it excludes all k=58 obstructions at r30 under the verified degree cap. k59/60 still open.

Notation: a,b are the two exceptional deficit-two lows. Active vertices with full holes form a matching f. Their only types are U (unit singleton, no low hole), S (exceptional singleton, one missing low), D (two unit owners, one missing low). Every S or D has single-port coverage. A pure-unit pair consists of two U's. A good unit label has at least two pure U endpoints; it is isolated among lows and has at most one full hole. J consists of pure U whose own and mate labels are good. Hence each x in J has at most one inactive full neighbor, by the full/full commutator with its pure mate.

## 1. Two exceptional singleton endpoints collapse a whole full-hole row

Suppose at least two active vertices z1,z2 own the same exceptional low a. They are both S, so a is low-isolated (all their ports are single). Let m_1,m_2 be their omitted lows, w_i=f(z_i). Since W is matching w1!=w2, and full/full commutation for any full v with H[a,v]=1 gives
  1 + 1[v active] A[z_i,f(v)] = A[w_i,v]+A[m_i,v],
every full hole of a lies in N(w_i)∪N(m_i), for each i.

The whole H row of a has 114 holes, at most 57 low, so at least 57 FULL holes. If m1!=m2, the intersection between the two neighborhood unions has at most four vertices: all four cross pairs of vertices are distinct (w_i full, m_i low), and two distinct vertices share at most one neighbor. Contradiction. All active exceptional singleton owners of a therefore omit the SAME low m.

Since w1,w2 still distinct, every full hole outside N(m) lies in N(w1)∩N(w2), size at most one. Thus
  57 ≤ |H[a,R]| ≤ |N(m)∩R|+1 ≤57.
Equality throughout: m is a unit low of degree56, all its neighbors are full, and H[a,R]=N(m)∪{v0} for exactly one further full vertex v0. Also |H[a,D]|=57, meaning a is not within distance two of any other low. This does not assume anything about omitted ordinary owners or their frequencies.

Consequence A. There is at most ONE active crossed port owning a and missing b: if two, both would have m=b, contradicting m unit. Symmetrically ≤1 active crossed port in reverse direction.

Consequence B. If b has at least two active owners, its full-hole row is N(m_b)∪{v0}, with m_b unit. Among vertices adjacent a, at most one is also adjacent m_b, by girth (a and m_b distinct). Therefore at most TWO full vertices can both own a and miss b, active or inactive. Symmetric statement if a repeats.

## 2. Every pure-good vertex needs a crossed port

For x∈J, mate y=f(x) is a unit singleton, with owner j unit. For an exceptional low a, (AH)_{a,x}=0 because H[D,x]=0, the sole full hole y owns j, and a is not j; δ_x=0 and a not adjacent x. Thus (HA)_{a,x}=2. Similarly for b. Summing gives four exceptional holes charged among the ordinary ports of x.

The sole low port of x pays at most two exceptional holes. Among full ports, a unit singleton pays none: if nonactive it already misses j by commutator with y, if active it is a covered U with no low hole. At most one port has two low owners. If both are unit, it pays at most one exceptional hole (nonactive has two holes including j, active D has exactly one low hole). If a full port owns either special, it cannot miss that same special, and any hole at the other special constitutes a crossed port. If a port owns both specials, it misses neither. Therefore in absence of any crossed port total exceptional charges are at most three, contradiction. Every x∈J touches a full neighbor owning a and missing b, or the reverse. This recovers Parmenides's crossed-port observation by a literal local budget; in particular no need to infer all crossed ports are singleton.

## 3. Directional capacity ≤171, contradiction

Fix direction a→b (port owns a, misses b). Active crossed ports account for at most 57 vertices of J, by Consequence A and degree cap. For an inactive crossed port z adjacent x∈J:
- x has at most one inactive full neighbor, so this z is it.
- The special b is not a low neighbor of x, and b must be reached through some full port (x's own low unit is isolated and does not reach b). The port z does not own b, since it misses b. Hence the b-port is another full neighbor, and must be ACTIVE. Any active vertex owning b is an S singleton (active doubles only unit-unit).
- If b has at most one active owner, all such x therefore neighbor that sole vertex, capacity at most57.
- If b has at least two active owners, Consequence B says only at most two full ports anywhere own a and miss b. Thus those inactive crossed ports cover at most114 vertices of J.

Hence in either case one direction serves ≤57+114=171 possible x. Both directions together serve ≤342, whereas |J|≥1864. Contradiction.

So the matching cannot exist. The conclusion is actual full-full holes excluded in the two-weight-two inventory. With the weighted-three and k57 closures and no-hole integral repair, deficit30 now reduces to k=59 or60 deficient vertices. It is not yet full deficit30 or a Moore existence decision.

Historical mechanism connections: the same-owner pair pins a whole exterior row (two-shore named connector), then the repeat forces the exact unique low fiber. This is a weighted analogue of the zero-spare exceptional overlap, using two copies of an exceptional owner rather than a parity cancellation. 
