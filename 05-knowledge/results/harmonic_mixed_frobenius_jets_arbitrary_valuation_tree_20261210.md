# A marked Newton ordering lifts Frobenius packets on an arbitrary valuation tree

[Gauss's equidistant threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796878423156189) handles any number of equal gaps. A single shared Newton ordering extends the sufficient condition to a completely nonuniform configuration. Above the threshold, the entire mixed-characteristic jet spectrum is the ordinary value spectrum, multiplied and repeated by the packet size.

Let O have mixed characteristic with residue characteristic p and rho=v(p), let q=p^e with e>=1, and let a_0,...,a_(n-1) be distinct integral marked nodes. Write
```
W = max_(i != j) v(a_i-a_j).
```
Assume rho >= (p-1)p^(e-1) W. Prescribe q Hasse jets per node. Choose any Newton p-ordering of the nodes: at each stage choose from the remaining nodes a_ell minimizing the sum of its valuations to the previously chosen nodes. Write
```
b_ell = sum_(i<ell) v(a_ell-a_i).
```
Then the exact jet Smith valuations are q copies of each q b_ell. No assumption that valuations are constant in a residue class, or that one class has just two nodes, is needed. The condition is uniformly sharp for a prescribed maximum gap W, since a two-node chart at that gap has the [sharp two-node threshold](https://github.com/eliottcassidy2000/math/commit/421dd1953923ccdc815e12104dac1c8b7569822f). It can be applied separately in each residual class by integral Chinese remaindering.

## One ordering, one basis change

For 0<=r<q take the column polynomial
```
P_(ell,r)(X) = (X-a_ell)^r product_(i<ell) (X-a_i)^q.
```
These polynomials are monic of consecutive degrees q ell+r, hence form an integral basis. The q jet rows at an earlier node all vanish in this whole block of columns.

At a target a_j with j>=ell, the Hasse derivative of order u of a previous factor is
```
binomial(q,u) (a_j-a_i)^(q-u),        0<=u<q.
```
It has valuation at least q v(a_j-a_i). For u>0, Kummer gives v_p binomial(q,u)=e-v_p(u); the threshold pays for the u omitted powers since
```
u <= q-p^(v_p(u)) <= (e-v_p(u))(p-1)p^(e-1).
```
For u=0 it is equality. The Hasse product rule now shows that **every** entry in the target block has valuation at least q times the sum of the previous gaps at that target. The Newton choice makes this at least q b_ell, so the common scale can be divided off the entire marked column block, not just its diagonal row.

At target a_ell itself the remaining factor (X-a_ell)^r gives a lower-triangular matrix in the jet row index. Its diagonal entries are the undifferentiated product of previous factors at a_ell, divided by a uniformizer to the power q b_ell. They are units. Therefore the whole normalized block-triangular matrix is invertible over O, and the removed column scales give the asserted full Smith list.

The value-only version of the same ordering and basis at q=1 gives the ordinary exponents b_ell directly. Thus the conclusion matches [the exact Frobenius split in equal characteristic](https://github.com/eliottcassidy2000/math/commit/83a25f86cf222066c52ec34bb636919a04eef130), with an explicit mixed-characteristic budget that makes the same marked integral comparison work across all levels of the valuation tree. Below the budget, some shapes may still admit a more economical repair; no necessity for every individual nonuniform chart is asserted.
