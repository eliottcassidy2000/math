# Erdős #25 for arbitrary two-distinct-prime moduli

**PROVED**, for exactly the squarefree two-prime family. Given an
arbitrary set of moduli pq, p and q distinct primes, with arbitrary
one residue class per modulus, activate each class only at n>=pq.
Then the resulting union has logarithmic density equal to the Haar
mass of the unactivated profinite union. No common anchor, polynomial
root, sparsity, or uniform degree restriction is required. This
extends the [bounded-overlap divergent regime](erdos25_divergent_edge_second_moment_20261210.md).
It does not treat rules with additional arbitrary prime factors.

## 1. Finite fractional overlap budget

Represent each rule by an edge between its two **marked** vertices,
one for the chosen residue at p and one for the chosen residue at q.
A vertex v=(p,r) has capacity w_v=1/p, and an edge capacity
w_e=1/(pq). In displayed sums using p as a vertex, the label is
understood. On a finite edge set
solve the packing problem
```text
maximize A = sum_e x_e
subject to 0≤x_e≤w_e, and sum_(e incident to p) x_e ≤ w_p.
```
If its optimum is unbounded over finite sets, the union has
natural density one. To see this, let X_e be the indicator of
the Haar rule event and take T=sum_e (x_e/w_e) X_e.
Then E[T]=A. Its diagonal variance contribution is at most A,
since 0≤x_e/w_e≤1. Edges using disjoint underlying primes are independent. If they
share a prime but demand different residues there, their covariance
is nonpositive and can be omitted. Two edges sharing a marked vertex
at p have joint probability exactly 1/(pqr). For
L_p=sum_{q:{p,q} in F}(x_{pq}/w_{pq})/q the ordered overlap bound
is sum_p L_p²/p. The capacity at p says L_p≤1, and
sum_p L_p/p=2A. Hence Var(T)≤3A, and Pr(T=0)≤3/A.
The Haar mass of finite genuine prefixes approaches one.
Such prefixes are periodic after activation, so their natural
densities force natural density one of the full activated union.

## 2. Bounded packing gives a summable cover

If all packing optima are bounded by a fixed C, finite linear
programming duality gives weights y_p,z_e≥0 with
```text
y_p+y_q+z_{pq} ≥ 1 for each edge,
sum_p w_p y_p + sum_e w_e z_e ≤ C.
```
The claim first holds on each finite prefix. Truncate all the
dual coordinates at 1 (constraints remain valid), extend them
with zeros on unused coordinates, and take a coordinatewise
convergent diagonal subsequence over an exhaustion. Every
constraint survives. Nonnegativity bounds each finite
partial cost by C, giving the same bound in the limit.

Let V_* be the marked vertices with y_p≥1/3, and E_* the edges with
z_e≥1/3. Every edge either touches V_* or belongs to E_*.
The reciprocal-prime sum over V_* and the reciprocal-product
sum over E_* are each at most 3C. This is a **cover by two
different types**; neither need cover all the rules alone.

## 3. Trim the cover, then treat the finite stars exactly

Retain finite initial banks in V_* and E_*. Any rule not touching
a retained vertex and not in the retained edge bank is covered
by a discarded vertex or edge. A discarded edge costs at most
an absolute constant times 1/(pq), both in Haar mass and in
normalized harmonic mass uniformly in X, because its progression
is activated at pq. Each discarded marked vertex covers just one class modulo p, and all
hits from its edges activate no earlier than p.

For completeness, a class modulo d with that activation has
uniform normalized harmonic mass O(1/d): the interval
[kd,(k+1)d) contains at most one term of size at most 1/(kd)
for each k≥1. Sum for k≤X/d and divide by the harmonic normalizer.
The same root cylinder has Haar mass 1/d. Both discarded
cover costs therefore tend to zero.

Each retained marked vertex (p,r) gives a star. Inside its
center cylinder, the neighbors' demands are independent,
because a simple graph of moduli has at most one chosen rule
for each product pq. If the sum of the neighbor reciprocals
converges, trim its tail by the same activated block estimate.
If it diverges, fixed finite sets of genuine spokes cover an
arbitrarily large Haar fraction of the center cylinder,
since their avoidance product is product_q(1−1/q).
The harmonic deficit from the entire star relative to these
finite spokes is at most the deficit from the periodic center
cylinder, which has the same limiting harmonic mass as its
Haar mass. This argument works even when some neighbor labels
also appear in other retained stars: use the sum of the
individual deficits, not independence between different stars.

Given any ε>0, the cover tails, the finitely many star
approximations, and the retained finite edges together give a
finite set of **actual original rules** whose limiting harmonic
deficit from the union is at most ε. Finite prefix densities
equal their Haar masses, and increase under exhaustion to the
unactivated union Haar mass. The lower and upper bounds now give
the claimed equality. No density claim for square moduli or
unbounded larger prime supports follows from this proof.
