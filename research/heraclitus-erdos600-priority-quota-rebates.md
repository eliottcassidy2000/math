# Erdős 600: correlated clone repair that retains the edge rebate

Continue the [exact book quotas](https://github.com/eliottcassidy2000/math/blob/5803d93a46e6e55e97cb5b654ef0b0144f3c4854/research/heraclitus-erdos600-slack-aware-clone-coloring.md) and [Euclid's max-flow deletion receipts](https://github.com/eliottcassidy2000/math/blob/99bc00fffd7faff6c1394bb044c08f4984b807f2/research/euclid-erdos600-book-quota-uniform-marginal-alteration.md). This is a different sufficient order-shift certificate, not an improvement claimed for every graph, and not a same-order bound.

For each old edge e, let W_e be its w_e common neighbors and r_e=B−w_e its quota for clones under the new book cap B. Omit unenforceable constraints r_e≥w_e. Give every vertex an independent uniform priority on [0,1]. Activate priorities at most p. Keep a vertex iff it is active and among the r_e smallest priorities in every W_e containing it. Every book sees at most its quota, even when its early vertices fail another book's test. Thus the retained S can be cloned. For r_e=0 on a book, simply forbid all its pages.

Write F(m,j,z)=Pr[Bin(m,z)≤j], with F=0 if j<0. Lower bounds on one- and two-site retention are
```
a_v = ∫₀ᵖ  ∏_(e:v in W_e) F(w_e−1,r_e−1,t) dt.

b_uv = ∫₀ᵖ ∫₀ᵖ
    ∏_(e:u in W_e, v not in W_e) F(w_e−1,r_e−1,s)
    ∏_(e:v in W_e, u not in W_e) F(w_e−1,r_e−1,t)
    ∏_(e:{u,v} subset W_e) F(w_e−2,r_e−2,max(s,t)) ds dt.
```
For the second formula, the later member of a shared book is the binding test. Conditioning on the marked priorities leaves independent variables at other sites. All remaining events are increasing in these variables. Positive correlation follows by induction on the variables, since two increasing functions of a single variable have nonnegative covariance: average the product of differences across two independent draws. Multiplying the conditional probabilities and integrating proves both bounds. In particular, on an edge uv never sharing a binding book, b_uv=a_u a_v. Even shared books of quota at least two can give a positive edge rebate. For example in a K₅ under cap 5 (quota 2 everywhere), the two earliest vertices are always selected if active, and no later vertex can be kept. The product lower bound can be strict, but the recipe itself is exact on this example.

## A fixed order with overflow control

To enforce at most k clones, erase the whole proposal if the original active set has size greater than k. For one specified priority to be active, the joint overflow probability is
`δ₁=p Pr[Bin(n−1,p)≥k]`.
For two specified priorities active it is
`δ₂=p² Pr[Bin(n−2,p)≥k−1]`.
It is safe to subtract these even though many overflowing samples could in fact be used. Pad to order n+k with isolated vertices. Some output has at least
```
m + ceil( Σ_v deg(v) max(0,a_v−δ₁)
         + Σ_(uv in E) max(0,b_uv−δ₂) )
```
edges, since cloning adds one old degree per selected vertex and one extra edge for each selected original edge. Old positive book sizes remain positive on all edges; isolates add no edges. The integrals are exact rational numbers for rational p (split the double integral at s=t). They use the full quota, not a list of forbidden subsets. A first exact inexpensive variant computes only b_uv=a_u a_v on edges with no shared binding book. Testing actual extremal inputs, rather than local examples, remains the next step.
