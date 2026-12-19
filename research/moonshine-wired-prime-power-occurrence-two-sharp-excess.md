# Two occurrences suffice to attain the odd-prime extremum, but remove the binary surcharge

This sharpens [Gauss's unrestricted cover-excess profile](https://github.com/eliottcassidy2000/math/blob/9cc439fd594abdce543677c1d739d1c7d1022c90/research/gauss-wired-prime-power-exact-worst-cover-excess.md) within the exact-cover wiring gadget. Each row is a set of P-1 names, where P=p^h, the ground set has q(P-1) names, and s=tau-q is the minimum cover excess. Universal unit and P-legs fill residual row margins as in [the original reduction](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md). Assume each name occurs in at most two rows. Then the exact maximum, over such boards at a fixed s, of their *optimal* p-adic loss is
```
p odd:       (P-1)s/(p-1),       P>=3;
p=2:         (P/2-1)s,          P>=4.
```
For binary P=2 all rows have one name and s=0. In contrast to the unrestricted binary bound, there is no additional max(0,floor(s/2)-1) term. The extremizing overlap graph can be a matching, so these are not heavy, high-arity spine effects.

## Upper bound by one marked parity orientation

Fix a minimum cover S. Each selected row has a private name *relative to this cover*, hence every assignment into the cover uses it. Overlap names among the selected rows are graph edges on S (parallel edges allowed). Assign a shared name to one of its endpoints; its unassigned endpoint has one vacancy. Thus row vacancies w_i are the outdegrees of an orientation of the overlap graph, and
```
sum_i w_i = (P-1)s.
```
Each row has at least one relative private name, so the overlap multigraph has maximum degree at most P-2.

For a p-power D dividing P, the [named-margin transport formula](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) gives the optimal filling loss at that digit as
```
max(0, (P/D)s - sum_i floor((w_i+1)/D)).
```
For odd p, ignoring the last term gives the stated upper bound after summing. For p=2 we can make the D=2 loss zero. In a connected nontrivial component with v_i vertices and e_i edges, any outdegree parity vector whose sum is e_i mod 2 is attainable: orient the nontree edges arbitrarily, then work up a spanning tree from its leaves to fix the requested parities. Pick at least v_i-1 odd vertices; one of v_i,v_i-1 has the needed parity. Writing b for the total number of odd vacancies, the degree bound gives
```
b >= sum_(nontrivial i) (v_i-1) >= sum_i v_i/2 >= sum_i e_i/(P-2) >= s.
```
The sum for the middle term includes nontrivial components only; isolated rows contribute no edges. In fact sum e_i=(P-1)s. Therefore
```
sum_i floor((w_i+1)/2) = ((P-1)s+b)/2 >= Ps/2.
```
Only D>=4 can contribute; their maximum total is (P/2-1)s. This extends [the occurrence-two capacity-four identity](https://github.com/eliottcassidy2000/math/blob/2c41aeb23a44f3398a6abe386d0e4584887bef8c/research/gauss-wired-polarization-exact-cover-singleton-cost.md), whose upper coefficient becomes one at P=4.

## Matching extremizers

For s>0 use M=(P-1)s disjoint pairs of rows; each pair shares one name and each row has P-2 distinct private names. Every row is forced, so tau=2M. The ground set size is (P-1)2M-M=(P-1)(2M-s), giving exactly the chosen s. Each shared name leaves exactly one of its two rows with vacancy one, the other with vacancy zero, independently of all assignments. Hence used residual row margins are always 1 or 2. For every D>=3 their floor contribution is zero, so the upper loss of those scales is forced. At D=2 the contribution M kills the binary first-scale deficit. All possible assignments have the same profile, so optimizing over assignments cannot reduce the lower bound. At s=0 take disjoint rows and an exact cover.

The cancellation is a parity choice on a whole overlap component, analogous to the [signed path repair for separated heavy books](https://github.com/eliottcassidy2000/math/blob/bc767b14d93f414d1b49ca747e71f4145adb8df2/research/erdos151-unbounded-spine-book-palette-signed-paths.md), not a greedy correction at an individual row. It does not extend by this proof to names with three or more occurrences: one shared name then records several vacancies but no longer has just the two endpoints of a graph edge.
