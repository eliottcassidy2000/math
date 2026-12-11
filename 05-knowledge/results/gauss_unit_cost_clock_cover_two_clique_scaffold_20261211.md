# Two compulsory cliques suffice for the robust unit-cost cover gadget

This compresses [Euler's all-distance unit-cost Vertex Cover gadget](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796990816579449). It trades the uniform layer-size property of [Riemann's satellite construction](https://github.com/eliottcassidy2000/math/commit/81599f02ad626f6d5a15e572b79ab4f64dc23212) for only two auxiliary layers on each input edge, at every D. All reports have unit cost, pairs are simple, and the robust bank and its cut LP have exact Vertex Cover counterparts.

Let F have E input edges and maximum degree at most three. For any cut target D>=2, there are exactly 3E nontrivial layers, of sizes D+1 or D+2, with pair incidence at most three. The two optima are
```
integer:  [(D^2+5D-2)/2] E + tau(F)
cut LP:   [(D^2+5D-2)/2] E + tau_f(F).
```
This reduces the compulsory scaffold per input edge from order D^4 in the individual-forcing construction to order D^2. For fixed D the construction retains Euler's L-reduction: a bank above the optimum yields a cover with no larger excess, and E<=3 tau(F).

## The compressed forced scaffold

Take a common hub h and one clock per graph vertex. For each input edge uv, make D-1 private helper clocks A and one private sentinel w. Use three layers:
```
main:           {h,u,v} union A
nonhub clique:  {u,v} union A
hub clique:     {h,w} union A .
```
Each auxiliary D+1 layer forces every one of its pairs: its D-count singleton cuts cannot otherwise be paid. The two cliques share exactly the helper pairs. Between them they force every main-layer edge except hu and hv. They force D extra edges outside the main layer, one from w to h and D-1 from w to the helpers. This proves the stated baseline either by counting main nonspokes plus D or by subtracting the common helper clique from two full cliques.

In each main layer, the complete nonhub clique remains; the hub has D-1 fixed neighbors. Only the cut with the hub on one side and every nonhub clock on the other is short. Indeed any other cut whose sides contain a nontrivial split of the D+1 nonhub clocks already crosses at least D clique edges. Thus hu+hv>=1 is necessary and sufficient, even for the fractional cut LP. The whole choice graph is exactly the original vertex-cover inequality system. Different input blocks share no compulsory pair, and a helper pair may belong to its main layer and both auxiliary layers; a spoke belongs to at most three main layers. A separate prime for each layer realizes this incidence structure by squarefree periods.

One extra sentinel is minimal within the strategy of forcing the hub–helper edges by D+1 cliques without forcing either decision spoke. The main layer has only D clocks after deleting u and v, so no allowed compulsory clique of that size containing the hub can be formed just from those clocks.

## A budget/overlap tradeoff

For any b>=max(3,max degree of F), group the input edges into pools of at most b and reuse one sentinel w within each pool. The only baseline pair shared across different blocks is then hw, appearing at most b times. The exact same cover correspondence gives baseline
```
[(D^2+5D-2)/2 - 1] E + ceil(E/b)
```
for both the integer and fractional optima. This saves E-ceil(E/b) physical reports and the corresponding number of sentinel clocks. It is an explicit tradeoff, not a lower bound on all possible gadgets.

## Replay

For D=1 through 12, list all four spoke selections and enumerate the cuts of the main layer with the scaffold present. All 48 configurations and 65,472 individual cuts verify that the empty selection alone fails. The exact reduction and cost formulas do not depend on the finite replay.
