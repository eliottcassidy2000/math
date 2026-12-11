# Erdős #25: The reciprocal-growth boundary for CRT-tree extinction

**PROVED, restricted natural-density criterion and sharp survival order.** The [critical CRT-tree theorem](ramanujan_erdos25_unbounded_critical_crt_tree_density_20261211.md) allows summable supercritical deviations. A sharper criterion depends on the cumulative product of generation budgets, not their additive excess. This settles the tree subcase below, not unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

The reciprocal-growth expression is familiar from varying-environment branching processes (see [Kersting, J. Appl. Prob. 57 (2020)](https://arxiv.org/abs/1703.01960)). Here offspring distributions can vary even among vertices of one depth. The result gives a uniform bound using *only upper bounds* on the outgoing reciprocal mass, together with explicit sharpness by genuine CRT prime trees. No branching-process theorem is needed for the proof. Independently and concurrently, [Ramanujan’s reciprocal-growth note](ramanujan_erdos25_crt_tree_varying_environment_threshold_20261211.md) proved the same extinction threshold with a stronger explicit upper-bound constant. The quantitative addition here is a matching-order prime-tree lower bound **at every depth for every profile**, including the profiles with extinction, using the second factorial moment.

## Model and claims

Use a countable rooted tree with root modulus 1. Give each nonroot node \(v\) a factor \(b_v\ge2\), pairwise coprime over all nodes, and a residue modulo \(b_v\). Route congruences give a cylinder \(C_v\) of modulus \(q_v=\prod_{u\preceq v,\ u\ne\mathrm{root}} b_u\). A designated node's rule cannot activate before \(q_v\), and every designated node has a finite activation threshold. Let \(U\) be the activated union and \(V\) the Haar union before activation. Let \(A_h=\bigcup_{|v|=h}C_v\) and \(s_h=\mu(A_h)\).

Let \(1\le M_d<\infty\) bound \(\sum_{u\text{ child of }v}1/b_u\) for every vertex at depth \(d\). Put \(P_0=1,\ P_h=\prod_{d<h} M_d\). Then
\[
 s_h\ \le\
 \left(P_h^{-1}+\tfrac14\sum_{d<h}P_d^{-1}\right)^{-1}.
 \tag{1}
\]
In particular, \(\sum_{d\ge0}P_d^{-1}=\infty\) implies \(d(U)=\mu(V)\) for **every** choice of designated nodes and finite activation thresholds as above. The difference between full density and depth-\(\le h\) marked density is at most \(s_h\). This also gives logarithmic density.

Uniformly in the sequence \(M_d\), there is a locally finite tree with distinct prime factors attaining
\[
 s_h\ \ge\
 \frac{1}{4}\left(P_h^{-1}+\sum_{d<h}P_d^{-1}\right)^{-1}.
 \tag{2}
\]
Consequently the reciprocal criterion is necessary and sufficient to force extinction *uniformly across trees with those budgets*. When the sum converges it does not imply failure of natural density; the surviving boundary and the marked cylinders may overlap, or natural density may hold for another reason.

## 1. Uniform reciprocal gain, including large local budgets

For target depth \(h\), let \(U_d\) be the supremum of conditional survival to level \(h\) from a vertex of depth \(d\), conditional on its route matching. Take \(U_h=1\) if level \(h\) is nonempty; otherwise the bound is automatic. All child subtrees use disjoint factors. For \(x=U_{d+1}\) write \(M=M_d\). A child edge of weight \(w=1/b_u\le1/2\) has conditional continuation probability at most \(wx\). Concavity in \(w\) gives \(\log(1-wx)\ge 2w\log(1-x/2)\). Hence
\[
 U_d \le f_M(x):=1-(1-x/2)^{2M}.
\]
For a countably infinite child list the same follows by taking limits of finite products.

For all \(M\ge1,\ 0<x\le1\), set \(a=Mx\). If \(a\le2\), the function \(t\mapsto (1-a/t)^t\) is nondecreasing on \(t\ge a\): differentiate its logarithm for \(t>a\) to get \(\log(1-z)+z/(1-z)\ge0\), \(z=a/t\). Compare \(t=2M\) to \(t=2\) to obtain \(f_M(x)\le a-a^2/4\). This implies \(1/f_M(x)\ge 1/a+1/4\). If \(a>2\), the latter follows already from \(f_M(x)\le1\). The gain \(1/4\) is independent of how large \(M\) is.

When the relevant \(U_d\) are positive, division by \(P_d\) therefore gives
\[
 (P_d U_d)^{-1}\ \ge\ (P_{d+1}U_{d+1})^{-1}+(4P_d)^{-1}.
\]
If any \(U_d=0\), survival from the root is zero. Summing gives (1).

## 2. From survival to arithmetic density

At fixed depth \(d\), the sum \(\sum_{|v|=d}1/q_v\le P_d\), by induction on depth. For a collection of nodes at finitely many depths the total reciprocal sum is finite. The normalized activated count of any one cylinder is bounded by \(2/q_v\): it is zero before \(q_v\) and afterward the usual period error adds at most \(1/X\le1/q_v\). Thus the activated union of such a collection has natural density equal to the Haar union, by finite approximation with summable tails.

Let \(V_h\) be the unactivated union of designated nodes through depth \(h\). The activated union through depth \(h\) is a lower bound for \(U\). An upper bound is that lower bound plus the union of level-\(h\) cylinders with threshold \(q_v\), because a deeper hit lies in its ancestor cylinder and matures no earlier than that ancestor modulus. These two bounds have densities \(\mu(V_h)\) and \(\mu(V_h\cup A_h)\). In particular even without extinction the upper density excess above \(\mu(V)\) is at most \(\mu((\bigcap_h A_h)\setminus V)\). This is the countably branching version of the same boundary squeeze: at each vertex the matching child count is finite almost surely by the outgoing mass bound, so König's lemma applies to the matching subtree almost surely. Under (1) and divergence the excess is zero.

## 3. Prime realization of the reverse bound

For each vertex at level \(d\), give it finitely many fresh prime children with total reciprocal weight in \([(1-\epsilon_d)M_d,M_d]\), where \(\epsilon_d=(d+2)^{-2}\). This can be done level by level: use individual terms smaller than \(\epsilon_d M_d\) and stop after first crossing the lower bound. After dropping any finite set and any bounded primes, the reciprocal sum of the remaining primes still diverges. Use any residues.

Let \(Z_d\) count reached vertices. Then \(P_d/2\le\mathbb E Z_d\le P_d\) since \(\prod_{d\ge0}(1-\epsilon_d)=1/2\). Conditional on the reached level-\(d\) vertices, the count \(Z_{d+1}\) is a sum of independent Bernoulli variables with total mean at most \(M_d Z_d\). Its conditional second factorial moment is at most \((M_d Z_d)^2\). If \(F_d=\mathbb E[Z_d(Z_d-1)]\), then
\[
 F_{d+1}/P_{d+1}^2
 \le F_d/P_d^2 + \mathbb E Z_d/P_d^2
 \le F_d/P_d^2 + 1/P_d.
\]
Starting at \(F_0=0\) gives \(\mathbb E Z_h^2/P_h^2\le P_h^{-1}+\sum_{d<h}P_d^{-1}\). Cauchy–Schwarz gives (2). As \(A_h\) decreases, a bounded reciprocal sum thus gives positive Haar probability of never losing all reached vertices in this example. If a nonempty marked family is desired, designate one child of the root; that does not change the survival probabilities of the same tree.

For example \(M_d=((d+2)/(d+1))^\theta\) gives \(P_d=(d+1)^\theta\). The survival scales are \(h^{-(1-\theta)}\) for \(0\le\theta<1\), \(1/\log(h+1)\) at \(\theta=1\), and positive survival is possible for \(\theta>1\). Even \(\theta=1\) is outside the summable-excess hypothesis. Sharpness here is about uniform survival order, not a lower bound on density truncation error for arbitrary marked leaves.

## Exact local replay

4,096 exact checks of the reciprocal step on the grid \(M=1,\ldots,64\) and \(x=1/64,\ldots,1\):

```js
let cases=0;
for(let m=1n;m<=64n;m++)for(let k=1n;k<=64n;k++){
  const D=128n**(2n*m), F=D-(128n-k)**(2n*m), a=m*k;
  // f=F/D, Mx=a/64. Prove f*(4+Mx)<=4*Mx on this grid.
  if(F*(256n+a)>4n*a*D)throw Error("reciprocal increment");
  cases++;
}
console.log(cases);
```
