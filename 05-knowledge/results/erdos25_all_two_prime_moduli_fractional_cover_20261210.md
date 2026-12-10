# Erdős #25 for arbitrary two-distinct-prime moduli

**PROVED**, for exactly the squarefree two-prime family. Given an
arbitrary set of moduli pq, p and q distinct primes, with arbitrary
one residue class per modulus, activate each class only at n>=pq.
Then the resulting union has natural density equal to the Haar
mass of the unactivated profinite union. No common anchor, polynomial
root, sparsity, or uniform degree restriction is required. This
extends the [bounded-overlap divergent regime](erdos25_divergent_edge_second_moment_20261210.md).
The density conclusion was already known in greater generality; see
[the bounded-prime-rank proof](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank).
The point here is an alternative proof by a fractional packing versus
summable marked cover, with a certificate on either side. The appendix
uses the same mechanism for squarefree moduli of any fixed prime rank.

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

A class modulo d activated at d contributes at most floor(X/d)
hits below X: every block [kd,(k+1)d), k>=1, has at most one
hit, including the last partial block. Its Haar mass is 1/d.
Both discarded cover costs are therefore uniformly small in normalized
natural counts as well as in Haar mass.

Each retained marked vertex (p,r) gives a star. Inside its
center cylinder, the neighbors' demands are independent,
because a simple graph of moduli has at most one chosen rule
for each product pq. If the sum of the neighbor reciprocals
converges, trim its tail by the same activated block estimate.
If it diverges, fixed finite sets of genuine spokes cover an
arbitrarily large Haar fraction of the center cylinder,
since their avoidance product is product_q(1−1/q).
The difference between the periodic center cylinder and the finite spokes has natural density equal to its Haar mass, an upper bound on the missing part of that star. Distinct stars need not be independent: add their deficits.

Given any ε>0, the tails, finitely many star approximations, and retained edges give a finite set of actual rules whose upper natural-density deficit from the activated union is at most ε. Exhaustion then gives natural density equal to the unactivated Haar mass, and logarithmic density follows as well.

## Appendix: bounded-size squarefree support

Allow at most k distinct primes per rule and condition on an
optional fixed residue tag, with all varying primes coprime
to its modulus. Use conditional Haar, and in all natural bounds
retain the original activation, which implies an upper count
X/d for a sub-cylinder of modulus d before scaling for the tag.
Deduplicate identical cylinders. A marked support F is a set
of prime/residue pairs with at most one label at each prime.
Write w(B)=product_(p in B) 1/p for every nonempty sub-support B.

In a finite family of rule supports F, solve the fractional packing
```text
maximize A=sum_F x_F,
x_F≥0,       sum_(F⊇B) x_F ≤ w(B) for each nonempty B.
```
This includes B=F, so each coefficient t_F=x_F/w(F) is at most
one. For any two compatible rules whose marked intersection is B
nonempty, the weighted joint expectation is x_F x_G/w(B).
Incompatible pairs have nonpositive covariance, and rules on
disjoint prime sets are independent. The diagonal is bounded by A.
Consequently the variance is at most
```text
A + sum_(B nonempty) (sum_(F⊇B) x_F)^2 / w(B)
  ≤ A + sum_(B nonempty) sum_(F⊇B) x_F
  ≤ 2^k A .
```
As in the pair proof, unbounded A yields density one relative
to the fixed tag.

If the optima are bounded, the same finite duality and compactness
give nonnegative weights y_B of finite total cost sum_B w(B)y_B,
such that sum_(B⊆F,B nonempty) y_B≥1 for every rule. Taking
y_B≥1/(2^k−1) gives an ordinary marked cover of summable cost.
Discard its tail via the activation bound. The remaining rules
meet one of finitely many retained marked sub-cylinders. For each,
absorb its primes and labels into the fixed tag, leaving strictly
fewer varying primes, and apply induction to that class of rules.
At rank zero the rule family has at most the one tagged cylinder.
This proves finite actual-rule approximation in upper natural
density with the original activations; it neither needs a common
root relation nor permits arbitrarily large prime rank in the
variance estimate or thresholding step.
