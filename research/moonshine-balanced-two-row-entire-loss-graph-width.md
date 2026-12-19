# Exact width to connect the entire balanced two-row loss graph

The [zero-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/83c20882f357f54e401844c71ece5217874bf237/research/moonshine-two-row-power-columns-exact-repair-width.md) only connected zero states. Positive-loss states themselves may be isolated at that width. There is an exact larger width for the full balanced model.

Take n>=2 even columns, each of capacity P=p^a, with two complete rows and first-row margin nP/2. A state is x in [0,P]^n with that sum; its loss is sum v_p(binomial(P,x_i)). A width-B batch is at most B elementary unit transfers between two occupancies, with the loss tested at the simultaneous batch endpoints. For integer L>=0, the minimum width making **all** states of loss at most L connected is
```
b = min(a, ceil(2 floor(L/2)/n)),
B_full = p^(a-b).
```
Compare the zero-endpoint width p^max(0,a-floor(L/2)), which can be substantially smaller. For example at p=2, P=8, n=4, L=4, zero states connect at width 2, while (4,4,4,4) is isolated below width 4.

## Upper bound: eliminate two partial columns at a time

A partial column x has cost a-v_p(x); a full or empty column costs zero. In any nonzero-loss state the greatest individual cost occurs at least twice, because the smallest p-adic valuation must occur twice in a row sum divisible by P. There are at least two partial columns. For L=0,1 only zero states exist and full-column swaps are available at width P.

Suppose L>=2 and b>=1. If the greatest current cost c is at least b, choose two columns with that cost. Transfer repeatedly in the same direction by p^(a-c)<=B_full until one reaches an endpoint. Both occupancies stay divisible by p^(a-c), so neither of their costs can exceed its original value c. The endpoint is reached exactly because all volumes and distances to endpoints are multiples of the step.

If instead the greatest cost is less than b, choose any two partial columns and transfer repeatedly by p^(a-b) until one reaches an endpoint. They may each rise to b, but the other n-2 columns cost at most b-1 each. Thus the whole cost is at most
```
(n-2)(b-1)+2b = n(b-1)+2 <= L.
```
The last inequality holds because n is even and b is bounded above by ceil(2 floor(L/2)/n). The transfer is feasible since all endpoints and the two starting occupancies are multiples of p^(a-b). In either case the number of partial columns drops. Continue until arriving at a zero state. Any two zero states can be connected at this width by exchanging a full and an empty column with batches p^(a-b), at cost at most 2b<=L.

## Lower bound: a saturated paired state

For L<2, two distinct zero states exist and each changed column requires P in one batch. If b=a, width one is already the minimal positive width. Otherwise put S=floor(L/2). Arrange columns in n/2 complementary pairs (x,P-x), preserving the balanced row sum. Distribute S among their individual per-column costs, keeping each cost at most b and taking at least one equal to b. This is possible by the definition of b. Use (0,P) for a pair of cost zero, and (p^(a-c),P-p^(a-c)) for a pair of cost c>0. The resulting state has total loss 2S and every occupancy is divisible by B_full.

Any nontrivial smaller-width batch changes at least two occupancies, neither by a nonzero multiple of B_full. Each changed occupancy therefore has new cost strictly greater than b, while its old cost was at most b. Total loss rises by at least two from 2S, violating cap L. The state is isolated below the stated width, completing the proof.

This is a finite arithmetic-tensor repair test. It neither requires nor computes a VOA construction, and the balanced total and equal column demands are essential to this particular sharp lower bound.
