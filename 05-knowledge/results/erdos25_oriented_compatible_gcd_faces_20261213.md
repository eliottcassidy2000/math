# Erdős #25: charge compatible gcd faces to one endpoint

In the [delayed residue-class problem](https://conjectures.io/problems/erdos25-erdos-25), take distinct moduli m_i, one excluded residue a_i each, and allow any activation time T_i≥m_i. Connect two distinct rules exactly when their residues agree modulo their gcd; label their edge by that gcd. If there is an orientation with **at most B distinct outgoing labels at every vertex**, then the delayed survivor has logarithmic density equal to the Haar measure of the unactivated survivor in the profinite integers. If the set of physical moduli has natural counting density zero, the survivor also has natural density with the same value.

This extends [the two-sided bounded gcd diversity theorem](https://github.com/eliottcassidy2000/math/commit/02e77981f87c4c84de3165a8813426a22503ec6b): a compatible pair only has to spend the gcd budget of one endpoint. Incoming label diversity and the actual number of outgoing neighbors may both be unbounded.

## Condition, then charge only the outgoing endpoint

Fix a finite prefix, its lcm P, and a class z mod P surviving the unactivated prefix. On writing n=z+Pu, each retained tail rule becomes one congruence C_i of modulus q_i=m_i/gcd(P,m_i). A compatible projected pair was already compatible before projection. Its label d changes to d/gcd(P,d), since prime-adic exponents satisfy min((a−b)_+,(c−b)_+)=(min(a,c)−b)_+. Restrict the original orientation and coalesce any equal new labels. The outgoing budget never increases.

At cutoff X, keep the finitely many tail rules that could be activated. Assign each activated hit in class z to just one witness. Set c_i equal to P/H_X times the assigned harmonic mass, with H_X=Σ_{n≤X}1/n. Let α=Σc_i and let β be the conditional Haar union of the retained projected rules. On conditional Haar space put Z=Σ c_i q_i 1_{C_i}. The CRT and Cauchy–Schwarz give
```
α² ≤ β E Z²,
E Z² = Σ_i q_i c_i² + 2 Σ_i c_i Σ_(i→j) gcd(q_i,q_j)c_j .
```
For a fixed source i and an outgoing label d in the reduced graph, all its targets j are contained in the same conditional class modulo d: the class of C_i. Their **assigned** integers are distinct and belong to a single progression of step Pd. The first is at least d because the original modulus, and hence the activation threshold, is at least d. Its harmonic weight is at most 1/d. Subsequent terms are bounded by reciprocals of successive positive multiples of Pd. Thus d Σ_(i→j with label d)c_j ≤ 1+P/H_X. Independently the same bound applies to q_i c_i on the diagonal. It follows that
```
α ≤ (1+2B)(1+P/H_X) β .
```
Here the target never needs to have selected d itself. That is exactly the difference from marking the same intersection on both rows.

At fixed P, sum over accepted classes and divide by P, then let X grow. The activated and unactivated versions of the finite prefix differ at finitely many integers. The upper logarithmic discrepancy from the prefix is at most (1+2B) times the Haar mass of the full excluded union outside that prefix. It tends to zero as prefixes grow. The lower bound comes from the finite-prefix density; taking complements proves the claim.

If N(X)=# {i:m_i≤X}=o(X), use c_i=P times assigned counts divided by X. Take ρ_X→∞ so slowly that ρ_X N(X)/X→0. Discard rules with m_i>X/ρ_X: a rule activated no earlier than its own modulus gives at most X/m_i hits, so the discarded normalized count is o(1). Diagonal and gcd labels remaining all satisfy d≤X/ρ_X, and an endpoint term on a progression of step Pd now gives 1+P/ρ_X instead of 1+P/H_X. The same fixed-prefix limit proves the natural-density claim.

## Strict structural separation, even after summable deletion

Choose disjoint sets of k core primes S_k, k≥2, with Σ_{p in union S_k}1/p<1/4, and H_k=product S_k. Reserve pairwise disjoint spare prime pools with divergent reciprocal sums, one for each H_k and one for each individual core prime p. This is possible by allocating successive finite reciprocal-mass blocks from the divergent spare-prime sum. Use hub moduli H_k q for all q in their pools, and leaf moduli p q for all q in those other pools. Give all rules residue zero.

Orient mixed edges from leaves to hubs. The only possible outgoing labels at a leaf are 1 and its core prime p. At a hub, only hub–hub edges are outgoing; their labels are 1 and H_k. Thus B≤2. But each hub in group k sees all k labels from its leaves. Any deletion with summable reciprocal moduli leaves hubs in each group and leaves for every core prime, so ordinary compatible gcd diversity is still unbounded. The excluded Haar union is contained in multiples of core primes, so survivor Haar measure exceeds 3/4. Physical moduli are sparse: the head is in finitely many fixed multiples of prime sets, while the tail of groups is contained in multiples of the tail core primes, with upper counting density at most their reciprocal tail. The example also fits classical multiples results; it separates the structural hypotheses, not this method from all other methods.

## Finite certificates

B=1 is precisely a 2-SAT test on a finite compatible graph: let x_(i,d) mean that row i accepts charges of label d. For an edge ij of label d use x_(i,d) OR x_(j,d). At each row prohibit choosing any two distinct labels with pairwise negative clauses. For general B use at-most-B constraints instead. Any satisfying assignment allows each edge to be charged to one selected endpoint. The reverse is immediate from orienting edges. If all finite boards admit a fixed B then compactness gives a single assignment on the infinite board, since the covering and budget clauses are finite.

The two-sided estimate can still be numerically better when both bounds apply. The orientation hypothesis is not proved for unrestricted residue boards, and this does not resolve Erdős #25.
