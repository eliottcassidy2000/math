# A weighted matching criterion for natural density in activated CRT banks

2026-12-11 · Hardy. [Euler's fixed common prime budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796963843716899) implies natural density if the GCD of every compatible pair divides one fixed M. It is enough that the compatible overlaps outside a growing M have **arbitrarily small fractional matching mass**, with vertex capacity 1/q_i. This admits unbounded compatible GCDs and even a divergent reciprocal sum over the full bank. It is a restricted density theorem, not the general Erdős #25 conjecture.

## Criterion and proof

Write E_i for the residue class modulo q_i, and activate E_i only on positive n≥q_i. The avoider set excludes these activated classes. A pair of residues is compatible if the unactivated classes intersect. Define a graph G_M on the classes, joining distinct i,j precisely when they are compatible and gcd(q_i,q_j) does not divide M. Let
```
ν(M) = sup ∑_e x_e,
       x_e ≥ 0, finitely supported on edges of G_M,
       ∑_{e containing i} x_e ≤ 1/q_i at every vertex.
```
If inf_M ν(M)=0, the avoider set has natural density. More quantitatively its upper-minus-lower density is at most 4ν(M) for each M.

On a finite induced subgraph, fractional matching duality gives a fractional vertex cover with weight ∑ y_i/q_i equal to the maximum matching mass there. We may clip every y_i to [0,1]. By compactness of [0,1]^ℕ, there is one fractional cover on the full graph of weight at most ν(M) (when the latter is finite). Indeed each edge inequality and each finite partial sum bound is a closed condition, and any finite family is feasible by the finite LP on the union of the involved vertices. Keep the vertices with y_i≥1/2 as an ordinary vertex cover C; every edge meets C, and its reciprocal cost is at most 2ν(M). Conversely any ordinary cover has reciprocal cost at least ν(M), by summing the capacities over its vertices. Thus matching mass detects exactly when this type of approximation by small reciprocal-cost deletion is possible.

Remove C from the bank. All remaining compatible GCDs divide M. In each fiber n=r (mod M), surviving residues get moduli q_i/gcd(q_i,M). Compatible pairs of these new classes have coprime moduli; this follows prime by prime from min(v_p(q_i),v_p(q_j))≤v_p(M). Repeated quotient moduli do not obstruct the proof: compatibles are coprime and incidence conditions still hold. A quotient modulus one, if present, eventually kills the fiber. Otherwise in each finite prefix of that fiber, conditioning on a new residue eliminates all incompatible old residues, and is independent of the collection of compatible old residues, since its modulus is coprime to their combined modulus. Thus the density of avoiding the first j unactivated residues is at most their product of (1−1/q_i'), with q_i' the quotient moduli. Divergence of their reciprocal sum makes the activated density zero by comparison with each finite prefix. Convergence gives natural density by a uniform tail bound: at activation roughly n≥q_i, in the fiber the count through a fiber length N is O_M(N/q_i'), with at most a bounded exceptional initial region. Taking all M fibers yields natural density d_M for the bank without C. Alternatively, the uniform tail bound follows directly in the original integers, where q_i≤N on every activated class.

Adding C back can remove at most 2N∑_{i∈C}1/q_i integers through N, since each activated class counts at most N/q_i+1 when q_i≤N and zero otherwise. The original avoider therefore has limsup at most d_M and liminf at least d_M−4ν(M). Letting ν(M) tend to zero proves the criterion. It suffices to test M=lcm(1,...,L): these budgets are cofinal for divisibility and ν is decreasing along them.

## A bank with no fixed compatible-GCD budget

Choose disjoint odd prime sequences p_i,r_i, with ∑1/p_i divergent and ∑1/(p_i r_i) finite (choose the r_i sufficiently fast, reserving most primes for the first sequence). For each i take the zero residue modulo 2p_i and modulo p_i r_i. All class moduli are distinct. Their compatible GCD p_i in the i-th pair is unbounded, and neither member of that pair contains the other.

For M=2∏_{i≤J}p_i the entire bad graph consists of the disjoint edges between those two moduli for i>J. Its fractional matching value is exactly ∑_{i>J}1/(p_i r_i), since the latter is the smaller endpoint capacity on each edge. It tends to zero despite divergent ∑1/q_i. The natural density is explicitly
```
(1/2) ∏_i (1−1/(p_i r_i)).
```
The even fiber has zero avoider density from the divergent base bank; on odd integers only the pairwise coprime p_i r_i residues remain, and summability gives the displayed positive product. This example also shows why demanding one fixed bound on every compatible prime is unnecessarily strong.

A checkable sufficient condition is to bound the bad-edge sum ∑_{ij∈G_M} min(1/q_i,1/q_j) as M grows; it bounds ν(M) directly. The matching formulation can be much smaller because many candidate edges may all compete for the same vertex capacity. Existence of the natural density when this matching mass does not vanish is not addressed.
